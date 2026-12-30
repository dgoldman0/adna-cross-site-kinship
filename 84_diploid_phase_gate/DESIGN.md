# Study 84. Does GLIMPSE2 diploid phasing preserve enough short-range linkage to justify a real ancient BAM cohort?

Registered before running any imputation, phase evaluation, or corridor transfer.
[Study 82](../82_linked_pattern_affinity/README.md) showed that short linked marker
pairs (`0.06–0.44 cM`) raise 200-generation regional corridor recovery by `+17.2`
percentage points with complete known diploid phase and `+6.4` points with known
diploid phase at sparse sites, while dropping to `+1.0` point under single-copy
pseudohaploid calls. [Study 83](../83_imputed_regional_affinity/README.md) ran
`GLIMPSE2` on single-allele ancient calls (`35.2%` of genotypes at `GP >= 0.99`)
and found no dependable gain from short pairs (`35` donor-swap reversals for pairs
alone versus `5` for frequencies).

Before downloading and imputing a large two-period ancient BAM cohort, this
zero-download Phase-A gate tests two concrete failure modes directly on existing
public data:

1. **Imputation shrinkage and correlated switch error (Module 1):** When real
   `GLIMPSE2` imputes 200-generation phased diploids from realistic diploid read
   counts (`0.5×`, `1.0×`, `2.0×`, `4.0×`) alongside Study 83's `1-allele`
   baseline, how well do imputed phase orientation, population haplotype covariance
   ($D_{st}$), and `4`-SNP local haplotypes survive—and at what depth (if any) does
   Study 82's linked-pattern advantage remain donor-robust and above shuffled
   controls?
2. **Real ancient divergence from modern donors (Module 2):** When `15` independent
   `>= 2.0×` real ancient read-count pileups already on disk are hypergeometrically
   thinned to `1-allele`, `0.5×`, `1.0×`, and `2.0×`, do they match Module 1's
   `GP >= 0.99`, heterozygote accuracy, and between-panel (`include` vs. `omit`)
   short-pair phase stability—or do prehistoric and non-European ancient genomes
   degrade faster under modern `1000 Genomes` donors?

## Pinned public inputs and zero-leakage donor split

All computations use the verified public archives pinned in Studies 73, 78, 81, 82,
and 83 (`COLLECTION = 5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`,
`BUNDLE = 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`,
`1,399` unrelated `1000 Genomes` Phase 3 donors in `modern.npz`, `1000g1240khdf5`
`all1240/chr{19..22}.hdf5`, GRCh37 `gmaps`, `GLIMPSE2` `2.1.0` AVX512 binary,
`adaptive_kinship 0.5.0`, `genetic_kinship 0.2.6`, `genetic_network 0.9.0`). Every
input digest is recorded in `outputs/inputs.tsv`.

- **Module 1 strict zero-leakage donor split:** The `91` European `evaluation`
  donors in [Study 81's donor split](../81_mesoscale_pattern_affinity/outputs/donors.tsv)
  (`34` south + `57` north) serve strictly as simulation founders and are excluded
  from both `GLIMPSE2` reference panels (`0` overlap):
  - `include` (`800` donors = `1,600` haplotypes): all `221` remaining unrelated
    European donors (`312 - 91`) plus the first `579` non-European donors in Study
    83's fixed seed-`831` ordering.
  - `omit` (`800` donors = `1,600` haplotypes): the first `800` non-European donors
    in the exact same seed-`831` ordering (identical to Study 83's `omit` panel).
- **Module 2 donor split:** Uses Study 83's exact `include` (`312` European + `488`
  non-European) and `omit` (`800` non-European) panels so Module 2 aligns directly
  with Study 83.
- **Marker grid and exclusions:** Keep biallelic single-base SNPs on chromosomes
  `19–22` that are polymorphic in both donor panels. All sites enter `GLIMPSE2`
  (matching real BAM imputation). All downstream genotype, phase, covariance, and
  affinity evaluations restrict strictly to **strand-unambiguous transversions**
  (`AC`, `CA`, `GT`, `TG`), excluding all intervals flagged `deep_ooa_or_pre_lgm` or
  `structural_or_pericentromeric` in [Study 73](../73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv)
  and trimming `0.5 cM` from each chromosome end.

## Module 1: Ground-truth 200-generation diploid `GLIMPSE2` titration

### Demography and full-chromosome haplotype painting

Using the `91` evaluation founders (`30` south + `50` north sampled without
replacement per province on each chromosome) and Study 81/82's exact Wright–Fisher
mating rules (`N = 80` adults, `40` couples, no full-sibling mating, Poisson
crossovers on the chr19–22 GRCh37 genetic map, no shared parents or grandparents
within sampled communities):

- Simulate `4` independent provinces (`6` provincial drift generations) splitting
  into `2` sister regions each (`8` regions total, `12` regional drift generations).
- From each of the `8` regional demes, split an `early` sister branch (`10`
  generations) and advance the continuing branch `10` + `100` generations (`110`
  generations total, matching Study 82's 100-generation turnover leg between early
  and late communities sharing an older regional founder).
- Sample `8` diploid individuals per community across all `8` early and `8` late
  communities (`16` communities, `128` individuals total). Track exact ancestor
  segment intervals on chr19–22 and paint true phased diploid genotypes across all
  polymorphic chr19–22 SNPs. Verify zero duplicate diploid genotypes and verify
  crossover rates against the genetic map.

### Nested sequencing-read likelihoods and controls

For each of the `128` simulated individuals across chr19–22 (fixed seed `84001`):

- Generate base `4.0×` diploid read counts `(r, a)` per site: total depth
  `D ~ Poisson(4.0)`, per-read alternate probability `e = 0.005` (`g = 0`), `0.5`
  (`g = 1`), `1 - e` (`g = 2`).
- Hypergeometrically thin `4.0× -> 2.0× -> 1.0× -> 0.5×` so depths are strictly
  nested per person and site with zero extra Monte Carlo noise across tiers.
- Construct the `1-allele` baseline (`Study 83` comparator) by drawing one random
  allele (`e = 0.005`, Phred `PL = 0,3,20` or `20,3,0`) at every site with thinned
  `1.0×` depth `>= 1` (`~63.2%` callability) and `0,0,0` otherwise.
- Convert diploid read counts `(r, a)` to exact binomial Phred genotype likelihoods
  `PL` (`e = 0.005`, capped at `255`, `0,0,0` when `D = 0`).
- **Imputation arms (`GLIMPSE2_phase_avx512`, 1 thread per process, fixed seeds):**
  - Primary depth ladder: all `5` tiers (`1-allele`, `0.5×`, `1.0×`, `2.0×`,
    `4.0×`) × `2` donor panels (`include`, `omit`) = `128 × 4 × 10 = 5,120` runs.
  - **Within-community site-shuffled null (`shuffle`):** Permute `(r, a)` pairs (or
    single-allele draws) independently across the `8` individuals within each
    community and site—preserving exact site-level community allele counts, read
    depths, and missingness while breaking within-person phase and linkage—at
    `1-allele` (`include`) and `2.0×` (`include` and `omit`) = `128 × 4 × 3 = 1,536`
    runs.

### Ground-truth phase, covariance, and regional-lift metrics

Evaluated on eligible unmasked strand-unambiguous transversions across chr19–22
(common MAF `>= 5%` and rare `0.5%–5%` in the pooled `1,399` donors; distance bands
`short: 0.06–0.44 cM` and `long: 1.77–2.15 cM` matching Study 83):

1. **Genotype and heterozygote accuracy:** `GP >= 0.99` fraction, overall hard-call
   genotype concordance, dosage $R^2$, and true-heterozygote recall and precision.
2. **Physical phase fidelity vs. known truth:**
   - Adjacent-heterozygote switch-error rate (SER per pair and per cM).
   - Doubly-heterozygous pair-phase concordance
     $P(\text{sign}(\hat h_{is}\hat h_{it}) = \text{sign}(h^{\text{true}}_{is}h^{\text{true}}_{it}) \mid g^{\text{true}}_{is}=g^{\text{true}}_{it}=1)$
     overall (counting missed heterozygotes as unoriented `0.5` credit and separately
     conditioned on called double-hets) across `short` and `long` bands and across
     fine distance bins (`0.01–2.5 cM`).
   - Exact phased orientation correlation $\text{corr}(\hat h_{is}\hat h_{it}, h^{\text{true}}_{is}h^{\text{true}}_{it})$
     where $h_{is} = P(\text{het}_{is})(\text{gt}_{is,0} - \text{gt}_{is,1})$ as in
     Study 83.
3. **Population haplotype covariance ($D_{st}$) fidelity & donor-LD shrinkage:**
   - Compute Study 83's exact within-community phased and unphased covariance
     $D_{st}$ for every `short` common pair across all `16` communities (and on the
     true phased ceiling and reference panels $D^{\text{ref}}_{st}$).
   - Measure: (i) Pearson correlation $r$ between period-centered imputed $D_{st}$
     and period-centered true $D^{\text{true}}_{st}$; (ii) shrinkage slope
     $\beta_{\text{signal}}$ regressing $(D^{\text{imp}}_{st} - D^{\text{ref}}_{st})$
     on $(D^{\text{true}}_{st} - D^{\text{ref}}_{st})$ (where $\beta = 1$ is zero
     shrinkage and $\beta = 0$ is total collapse to donor-panel LD); (iii)
     `include`-vs.-`omit` correlation and sign-reversal rate on centered $D_{st}$.
4. **Direct regional ranking on the `128` imputed individuals (`8 × 28 = 224` pairwise
   choices; `8` top-1 partner choices; `8` within-province sister choices):**
   Compare on identical endpoints:
   - `freq`: period-centered single-SNP frequency affinity (common endpoints, and
     common + rare endpoints).
   - `D_st_phase` and `D_st_unphased`: Study 83's short-pair covariance alone and
     combined with `freq` via leave-one-early-region-out standardized ridge
     regression (`λ = 1`).
   - `hap4` and `hap4_resid`: disjoint `4`-SNP local phased haplotypes (`0.06–0.44
     cM` span, MAF `>= 5%`), scoring full phased `16`-state haplotype frequencies
     and marginal-subtracted residual haplotype excess
     $\hat f(h_1 h_2 h_3 h_4) - \prod_{k=1}^4 \hat p_k(h_k)$ alone and combined with
     `freq`.
   Report rankings, same-province sister accuracy, `include`-vs.-`omit` reversals,
   and contrast against `shuffle` and `true_phase`.
5. **Calibrated transfer into Study 82's full 768-network (`1,536`-corridor)
   200-generation benchmark:**
   From Module 1's truth-vs.-imputed outputs at each `(depth, panel)`, extract:
   - Empirical `3 × 3` hard-genotype confusion matrix $P(\hat g \mid g)$ and
     heterozygote phase-switch model fitted directly to the empirical
     distance-dependent pair-phase concordance curve
     $c(d) = \tfrac{1}{2} + \tfrac{1}{2}(1 - 2\epsilon_{\text{pt}})^2 e^{-2\rho_{\text{sw}} d}$
     (correlated block Markov switch rate $\rho_{\text{sw}}$ per cM plus point
     flip $\epsilon_{\text{pt}}$).
   - Empirical covariance shrinkage $\alpha_{\text{cov}}$ and residual noise
     $\sigma_{\text{cov}}$ on $D_{st}$ (separately checking both genotype+switch
     perturbation alone and genotype+switch+donor-shrinkage perturbation).
   Run Study 82's exact 768-network (`384` fit, `768` calibration, `768` evaluation;
   fresh seeds `6000..7919`, `1,536` true turnover corridors, `<= 5%` whole-search
   false-corridor limit across all `5` histories, `4,000` paired calibration +
   evaluation bootstraps) under these measured real-`GLIMPSE2` error models across
   `1-allele`, `0.5×`, `1.0×`, `2.0×`, `4.0×`, and `true_phase`.

## Module 2: Real ancient high-coverage pileup calibration

Select all `15` `retained` independent non-held individuals from
[Study 83's archive audit](../83_imputed_regional_affinity/outputs/archive.tsv)
with mean chr19–22 read depth `>= 2.0×` across the `1000g1240khdf5` grid (`0`
shared family components):

- **Late European (`3`):** `CGG_2_018927` (`3.42×`), `CGG_2_106718` (`3.04×`),
  `CGG_2_106749` (`2.02×`).
- **Early Holocene / Prehistoric West Eurasian (`3`):** `KK1` (`10.19×`), `I1565`
  (`6.12×`), `OST002` (`2.31×`).
- **Non-European / Steppe / Siberia / Levant / Arabia / Canaries (`9`):**
  `RISE497` (`8.13×`), `I23448` (`5.79×`), `syr013` (`5.75×`), `AKB001` (`4.84×`),
  `I20705` (`3.92×`), `gun011` (`3.77×`), `I20549` (`3.62×`), `I11095` (`3.27×`),
  `I20309` (`2.94×`).

For each genome on chr19–22, hypergeometrically thin the observed read counts
`(rc, ac)` in a nested chain `full -> 2.0× -> 1.0× -> 0.5×` (matching exact mean
chr19–22 depth; where `full < 2.0×` does not occur since all `15` exceed `2.0×`),
plus `1-allele` (drawing `1` random read from the `1.0×` thinned pileup where
depth `>= 1`, `PL = 0,3,20` / `20,3,0`). Impute all `15 × 4 × 5 × 2 = 600` jobs
under Study 83's `include` and `omit` panels.

Evaluate on unmasked strand-unambiguous TVs (overall and by the three geographic/era
strata above):

1. `GP >= 0.99` fraction across depths.
2. **Direct high-depth diploid concordance:** At sites with unthinned depth `>= 8`
   and direct binomial posterior `>= 0.99` (`e = 0.005`), measure genotype
   concordance and heterozygote recall/precision across `1-allele`, `0.5×`, `1.0×`,
   and `2.0×`.
3. **Between-panel (`include` vs. `omit`) pair-phase stability:** Agreement of
   phased orientation $\text{sign}(\hat h_{is}\hat h_{it})$ on common `0.06–0.44 cM`
   pairs where both panels call heterozygous genotypes (plus unconditional
   orientation correlation), and concordance against full-depth `include` phasing
   on the `5` genomes with chr19–22 depth `>= 5.0×` (`KK1`, `RISE497`, `I1565`,
   `I23448`, `syr013`).
4. Direct comparison against Module 1's `include`-vs.-`omit` phase-stability curve
   at identical depths (`1-allele`, `0.5×`, `1.0×`, `2.0×`).

## Pre-registered Go / No-Go decision criteria

Recommend proceeding to a real two-period diploid ancient BAM cohort (**GO**) only
if **all three** criteria pass at a realistic ancient depth tier (`<= 2.0×`):

1. **Corridor survival (Module 1 -> Study 82 transfer):** Under the measured
   real-`GLIMPSE2` genotype + block-switch + donor-shrinkage model, linked patterns
   achieve **`>= +5.0` percentage points** additional true turnover corridor
   recovery over imputed single-SNP frequencies (paired 95% lower bound `> 0`,
   whole-search false-corridor rate `<= 5%`) under **both** `include` and `omit`
   donor panels.
2. **Direct covariance retention (Module 1):** Centered short-pair $D_{st}$ retains
   correlation `r >= 0.50` with true $D^{\text{true}}_{st}$ and donor-shrinkage
   slope $\beta_{\text{signal}} >= 0.35$ under both donor panels, and outperforms
   the within-community `shuffle` control.
3. **Real-ancient calibration transfer (Module 2):** Real ancient genomes at that
   depth achieve between-panel (`include` vs. `omit`) doubly-heterozygous
   `0.06–0.44 cM` pair-phase agreement `>= 75%` overall (`>= 70%` in prehistoric
   and non-European strata) and within `10` percentage points of Module 1's
   simulated curve at the same depth.

If any criterion fails across `0.5×`, `1.0×`, and `2.0×`, record **NO-GO** for a
large two-period BAM cohort and report the exact limiting bottleneck (switch error,
donor-LD shrinkage, real-ancient divergence, or depth floor `>= 4×`).

## Controls, pilot, and determinism

- **Pilot:** Before launching the full `7,256`-run `GLIMPSE2` batch, run a `< 30 s`
  pilot on chr22 (`4` simulated + `2` real genomes) verifying read thinning, `PL`
  formatting, `GLIMPSE2` wall-time per job, and exact zero-leakage donor disjointness.
- **Positive control:** Module 1's `true_phase` ceiling must achieve `r = 1.000`,
  `β = 1.000` on $D_{st}$ and reproduce Study 82's `> +10` pp corridor lift.
- **Null control:** Module 1's `shuffle` arm must collapse centered $D_{st}$
  correlation with true $D_{st}$ near zero and show no genuine linked gain over
  frequencies.
- **Reproducibility:** Replay chr22 end-to-end (`Module 1 + Module 2`) and the full
  Study 82 transfer at a second worker count (`8` vs. `14` workers) and verify
  byte-identical tables and array hashes. Track all scripts, `outputs/*.tsv`,
  figure, and standalone `verify.py` in Git.
