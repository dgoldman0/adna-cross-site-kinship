# Study 85. Do multi-marker rare haplotypes beat single rare SNPs for blind single-burial outlier attribution under ancient noise?

Registered before running any scoring, error titration, or real-burial audit.
[RECOGNITION.md](../../genetic-pattern-atlas/audits/RECOGNITION.md) showed that on
clean transversions with a pre-named donor population, scoring all `65,451`
`< 3%` MAF rare transversions individually (`AllRare`) outperformed the `8,425`
clustered rare transversions (`AtlasRare`) in regional classification and cold
`4 Mb` heterozygous scans. Conversely, [Study 73](../73_regional_lineage_markers/README.md)
and [Study 74](../74_pedigree_pattern_transmission/README.md) established that
filtered multi-marker rare haplotypes persist across millennia, transmit under
exact pseudohaploid Mendelian physics with zero `UDG = minus` inflation, and label
parent-of-origin in trios without modern reference panels.

This study directly tests the sharpest remaining operational claim for those
autosomal "mini-Y" clusters: given **one ancient burial (`n = 1`)** from a local
background cemetery with **no donor named beforehand**, do multi-marker rare
clusters outperform single rare SNPs (`AllRare`, `MatchedRandomRare`) and common
SNPs (`CommonTV`) under realistic ancient genotyping error, single-site batch
artifacts, and untreated `UDG = minus` libraries—both for **genome-wide blind
source attribution (Module 1)** and for **single-locus (`< 1 cM`) trace-ancestry
localization (Module 2)**, validated on **real held-out `fit` burials (Module 3)**?

## Pinned public inputs and strict split isolation

All computations run read-only on the frozen 45-panel archive verified by
`pattern_atlas.research.inputs.load_catalog`:

- **Catalog store (`atlas-catalog`):** manifest SHA-256
  `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` (`3,131`
  connected `rare_pair` clusters across `8,425` transversions; `3,660` `short_ld`
  windows).
- **Genetic Networks collection:** `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`.
- **Genotype bundle:** `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`
  (`13,152` dated biological individuals: `8,273` `catalog`, `2,069` `reference`,
  `1,853` deduplicated `fit_only` nuclear family representatives).
- **Discovery toolkit:** `adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`,
  `genetic_network 0.9.0`, `pattern_atlas 0.1.0`.

**Zero-leakage split discipline:**

- `reference` (`2,069` people) determines marker eligibility (`65,451` `< 3%` MAF
  transversions = `AllRare`, `8,425` `AtlasRare`, `8,425` 1-to-1 MAF- and
  coverage-matched non-atlas `MatchedRandomRare`, plus `CommonTV` = transversions
  inside the `3,660` `short_ld` windows) and the independent `PC1..PC10` basis
  used for Module 3 concordance.
- `catalog` (`8,273` people) fits **every** model parameter: cluster haplotype
  profiles (`fit_rare_cluster`), per-region frozen-`theta` two-copy EM weights
  (`π_{r,k}`, `p_{r,0}`), per-region Beta-smoothed single-SNP allele frequencies
  (`AllRare`, `MatchedRandomRare`, `CommonTV`), `PC1..PC10` regional centroids,
  and strictly `catalog`-only regional marker filtering.
- `fit_only` (`1,853` deduplicated nuclear family representatives) is strictly
  held out for evaluation across Modules 1, 2, and 3.
- **No leakage from Study 73 held-out replication:** Rather than using Study 73's
  `452` held-out-validated list to select markers evaluated on `fit`, we construct
  **`CatReg_Cluster`** and **`CatReg_Tier1` (`m >= 3`)** strictly from
  **coordinate-only structural masks** (GRCh37 pericentromeric, `< 0.20 cM/Mb`
  recombination desert, `chr17q21.31` inversion) plus **`catalog`-only**
  Out-of-Africa / pre-LGM exclusions and **`catalog`-only** `>= 5×` regional
  enrichment (`>= 4.0` expected `catalog` carrier copies). Exact overlap with
  Study 73's `452` / `123` catalog is logged descriptively without entering
  selection.

## Competing methods evaluated on identical observations

Every method receives the exact same local background (`B = NWEurope`, fitted on
`catalog` `iron_age_nw_europe + medieval_nw_europe`) and all `11` non-European
candidate global source regions (`REGIONS_12` excluding `Europe_and_PonticSteppe`,
each fitted on `catalog`):

1. **`CommonTV_SingleSNP`:** Exact copy-aware heterozygous single-SNP LLR across
   `short_ld` window common transversions (`e = 0.005`), plus `0.5 cM` window
   summed LLR for Module 2 single-locus localization.
2. **`AllRare_SingleSNP` (`65,451` TVs):** Copy-aware heterozygous single-SNP LLR
   over all reference-eligible `< 3%` transversions, evaluated under **both**
   fixed nominal error (`e = 0.005`) and **oracle error-matched** (`e = max(0.005, ε)`
   in Modules 1–2 so `AllRare` is never artificially handicapped by error-rate
   miscalibration).
3. **`MatchedRare_SingleSNP` (`8,425` TVs):** Identical single-SNP model over
   `8,425` non-atlas `< 3%` transversions matched 1-to-1 within chromosome to
   `AtlasRare` on `20` MAF × `10` reference call-rate quantiles.
4. **`AtlasRare_Cluster` (`3,131` clusters, `8,425` TVs):** Exact copy-aware
   two-copy cluster LLR (`two_copy_log_marginal`, `1` copy from source `r` + `1`
   copy from background `B` vs. `2` copies from `B`), evaluated under both nominal
   `e = 0.005` and oracle `e = max(0.005, ε)`.
5. **`CatReg_Cluster` & `CatReg_Tier1` (`m >= 3`):** Same exact two-copy cluster
   LLR restricted strictly to `catalog`-filtered non-structural, non-OOA/pre-LGM,
   `>= 5×` regionally enriched clusters (`CatReg_Cluster`) and their `m >= 3`
   multi-marker subset (`CatReg_Tier1`).
6. **`CatReg_Hard2` (multi-marker coherence gate):** Same `CatReg_Tier1` (`m >= 3`)
   clusters, requiring `>= 2` observed minor alleles within the cluster to emit a
   nonzero LLR (explicitly testing hard multi-marker error suppression against
   probabilistic partial-evidence scoring).
7. **Hybrids (`CommonTV + AllRare` vs. `CommonTV + AtlasRare_Cluster` vs.
   `CommonTV + CatReg_Cluster`):** Combined common + rare genome-wide trace-mixture
   log-likelihood.

## Module 1: Blind genome-wide `n = 1` outlier detection and source attribution

- **Local background and hidden donors (`fit_only`):** From `183` held-out NW
  European `fit_only` family representatives (`128` `iron_age_nw_europe`, `55`
  `medieval_nw_europe`), reserve `83` deterministic individuals as **pure-local
  negative controls (`α = 0%`)** (for exact `<= 5%` FPR threshold calibration) and
  use the remaining `100` as local background hosts for real-genotype admixed
  trials. Draw true hidden donors from all **`10` non-European regions with
  `>= 10` `fit_only` representatives** (`Americas`, `CentralAsia_Steppe_Xinjiang`,
  `East_SE_Asia`, `Anatolia_Aegean`, `South_Caucasus`, `Siberia_FarEast`,
  `Oceania_Pacific_ISEA`, `Levant_NearEast_Iran`, `South_Asia_Himalayas`,
  `SubSaharan_Nubia_Swahili`), while scoring **all `11` non-European regions**
  blindly as candidates (`30` trials per source region = `300` admixed burials per
  `(α, noise)` cell).
- **Linkage-preserving real-genotype mosaic admixture:** For `α ∈ {5%, 10%, 25%}`,
  simulate `10`-generation mosaic donor segments (exponential tract lengths,
  mean `10 cM` per chromosome, total heterozygous donor coverage `2α` of the
  autosome so diploid donor ancestry fraction equals `α`). Inside donor segments,
  each site independently chooses with probability `1/2` the real pseudohaploid
  observation of donor `d` and with probability `1/2` that of host `b`
  (preserving authentic cis-LD within every donor tract and authentic
  pseudohaploid heterozygous sampling, with callability parity verified in
  `cohort_qc.tsv`). For `α = 100%` (1st-generation migrant), use donor `d`'s
  real calls directly.
- **Noise and artifact stress ladder:** Evaluate all `300` admixed burials and
  all `83` pure-local negative controls under five identical perturbations:
  1. `clean` (`ε = 0%`): real ancient calls untouched.
  2. `err_0.5%`: independent symmetric allele flip at `0.5%` of called sites.
  3. `err_1.0%`: independent symmetric allele flip at `1.0%` of called sites.
  4. `err_2.0%`: independent symmetric allele flip at `2.0%` of called sites.
  5. `batch_0.5%`: systematic single-site artifact — select a fixed random `0.5%`
     subset of sites genome-wide and inject `25%` minor-allele flip bias at those
     sites (modeling unmodeled capture/reference/batch mismapping at isolated
     SNPs).
- **Trace-mixture blind score:** For each burial `i` and candidate region `r`,
  compute the exact fixed-prior trace-mixture log-likelihood
  $S(i, r) = \sum_c \log\bigl((1 - w) + w \exp(\text{LLR}_c(i; r \text{ vs. } B))\bigr)$
  with fixed $w = 0.10$ across all methods (preventing un-admixed background
  chromosomes from swamping `5%–10%` trace tracts without peeking at true `α`).
  Calibrate each method's outlier cutoff on the `83` pure-local negative controls
  at `<= 5%` FPR (`<= 4 / 83` false alarms, using the exact `95th` percentile of
  $\max_r S(i, r)$). Report:
  1. Outlier detection recall at `<= 5%` FPR.
  2. **Joint blind detection + Top-1 exact source accuracy** (passes `5%` FPR
     cutoff AND $\arg\max_r S(i, r) == r_{\text{true}}$).
  3. Joint detection + Top-3 accuracy, conditional Top-1 accuracy, and paired
     bootstrap 95% confidence intervals (`2,000` burial resamples).

## Module 2: Single-locus (`< 1 cM`) trace-ancestry attribution

On the exact same `300` admixed burials (`α ∈ {5%, 10%, 25%}`) and `83` pure-local
controls across all `5` noise regimes, score every individual locus `c` blindly:
$L(i, c) = \max_r \text{LLR}_c(i; r \text{ vs. } B)$,
$\hat r(i, c) = \arg\max_r \text{LLR}_c(i; r \text{ vs. } B)$.

A locus call `(i, c, r_hat)` counts as a **true positive** only if burial `i` is
admixed, locus `c` physically lies inside a **true donor ancestry tract** of
burial `i`, AND $\hat r(i, c) == r_{\text{true}}$. Any hit in a pure-local control,
outside a true donor tract, or naming the wrong source region counts as a **false
positive**. Evaluate across all methods (`AllRare_SingleSNP`, `MatchedRare`,
`CommonTV_Window0.5cM`, `AtlasRare_Cluster`, `CatReg_Cluster`, `CatReg_Tier1`,
`CatReg_Hard2`):

1. **Burial localization recall at `<= 5%` empirical locus FDR** (fraction of
   admixed burials with `>= 1` true localized & correctly attributed locus at the
   score threshold achieving `<= 5%` empirical locus FDR across pooled admixed +
   local controls; also report `<= 10%` locus FDR and `<= 0.05` false locus calls
   per pure-local burial).
2. **Mean true localized loci per admixed burial** at `<= 5%` locus FDR.
3. **Single-locus AUPRC** (ranking all `(burial, locus)` pairs) across every
   `(α, noise)` condition, plus stratification by host coverage band (`cf < 0.45`
   vs. `>= 0.45`) and donor region.

## Module 3: Real held-out `fit_only` burial audit (`1,853` independent genomes)

1. **Empirical `UDG = minus` false-outlier audit:** Restricting strictly to
   held-out European local panels (`iron_age_nw_europe`, `medieval_nw_europe`,
   `central_europe_steppe_ba`, `central_europe_neolithic_ca`, `slavic_period`),
   compare empirical outlier rates and locus-hit rates between real `UDG = minus`
   (`minus`, `ds.minus`, `ss.minus`) and `UDG = treated` (`half`, `ds.half`,
   `ss.user`) libraries, both overall and stratified by call fraction (`cf`).
2. **Real cross-regional outlier recovery on `carpathian_migration` (`343`
   `fit_only` burials) and Roman/Viking European cohorts:** Compare blind
   non-European scores and localized locus calls against independent
   `LOCO PC1..PC10` Mahalanobis/East-Eurasian ancestry distance, reporting ROC
   AUC, Spearman correlation, and descriptive dossiers of top localized real
   trace-ancestry burials (alongside documented misses).

## Pre-registered decision criteria, controls, and reproducibility

- **Module 1 (Genome-wide blind `n = 1` attribution):** Declare an operational
  advantage for multi-marker rare clusters over `AllRare_SingleSNP` only if at
  `α = 5%` or `10%` under realistic noise (`err_0.5%`, `err_1.0%`, or `batch_0.5%`),
  a cluster method beats `AllRare_SingleSNP` (both nominal and oracle-error) by
  `>= +5.0` percentage points on joint detection + Top-1 accuracy (paired 95%
  lower bound `> 0`)—or `CommonTV + Cluster` beats `CommonTV + AllRare` by
  `>= +5.0` points.
- **Module 2 (Single-locus `< 1 cM` trace localization):** Declare an operational
  advantage for multi-marker rare clusters only if they achieve `>= +10.0`
  percentage points higher burial localization recall (and `>= 2×` higher or
  statistically separated paired 95% lower bound `> 0`) than both
  `AllRare_SingleSNP` and `CommonTV_Window0.5cM` at `<= 5%` locus FDR (or
  `<= 0.05` false loci per local burial) under `clean` or realistic noise
  (`err_0.5%`, `err_1.0%`, `batch_0.5%`).
- **Positive control:** `α = 100%` (1st-generation migrants) on `clean` data must
  achieve `>= 85%` joint blind Top-1 accuracy for `CommonTV` and `AllRare`.
- **Null control:** Permuting region labels on `catalog` must collapse blind
  Top-1 accuracy to chance (`~1/11`) and locus FDR recovery to `0%`.
- **Determinism:** Run the entire pipeline twice on `geekom` at two worker counts
  (`12` and `8` workers), verifying byte-identical outputs (`cmp` exit `0`), plus
  synthetic unit tests (`test_outlier.py`) and offline `verify.py`.

## Diagnostic Calibration Addendum (v1 -> v2, pre-report)

Three concrete experimental confounds surfaced during the first full run's QC
and positive-control checks and were corrected while holding all pre-registered
decision thresholds unchanged:

1. **Host-vs-control coverage matching:** The initial random `83 / 100` split of
   held-out NW Europe individuals produced a `+4.6 pp` higher mean call fraction
   in hosts (`0.592`) than in pure-local controls (`0.546`), causing uncalibrated
   noise-sensitive scores to gain paradoxically under `0.5%` symmetric error.
   Replaced with deterministic call-fraction-stratified interleaving of the `183`
   NW Europe individuals (`83` local controls, `100` hosts; `|Δcf| < 0.005`).
2. **Blind 5-point profile log-likelihood (`max_g S(i, r; g)`):** Fixing the
   trace-mixture weight at `w = 0.10` with 1-copy het LLR violated Gibbs'
   optimality at `α = 100%` (failing the pre-registered `>= 85%` positive
   control at `~60%` exact Top-1 because more drifted regions outscored
   intermediate sources when negative LLRs were floored at `log(0.90)`). Replaced
   with a blind 5-point profile grid across `w ∈ {0.05, 0.10, 0.20, 0.50}` (1-copy
   het) and `w = 1.00` (2-copy donor) applied identically to all methods,
   hybrids, admixed trials, and pure-local controls without peeking at `α`.
3. **Ancestry-matched UDG stratification and Module 2 sister-region
   decomposition:** Added within-panel UDG strata (`nw_europe_only`,
   `central_east_eur`, `neolithic_eur`) in `m3_udg_audit.tsv` so Neolithic
   Anatolian ancestry is not confounded with library UDG status, and logged
   4-way macro-region and tract-only localization (`m2_tract_decomp.tsv`)
   alongside the unchanged primary exact-region Module 2 decision criterion.
