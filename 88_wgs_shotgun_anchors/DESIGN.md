# Study 88. Dense Whole-Genome Ancient Shotgun Anchors: Phase-0 Zero-Download Benchmark and Phase-1 Gate

Registered before extracting genotypes, running simulations, or scoring any
held-out target genomes. [Study 85](../85_outlier_source_attribution/README.md),
[Study 86](../86_mini_y_lineage_benchmark/README.md), and
[Study 87](../87_mini_y_time_depth/README.md) benchmarked multi-marker rare
transversion haplotypes ("mini-Ys") strictly on the `1240K`/`2M` capture grid
(`65,451` `< 3%` transversions genome-wide). Those studies established a clear
operational split: multi-marker rare haplotypes resist `0.5%–1.0%` genotyping
error and single-site batch artifacts far better than matched single rare SNPs,
yet suffer severe recall collapse because a sparse capture grid places only
`1–3` usable rare transversions inside most `< 0.5 cM` ancestral blocks.

This study tests the strongest technical version of the autosomal rare-haplotype
anchor concept: discovering dense rare-transversion clouds directly from a
handful (`K = 1..16`) of deeply sequenced whole genomes (`~5.60M` biallelic
SNPs on `chr19–22`, roughly `100×` higher rare-transversion density than
`1240K`) and scanning both modern whole genomes and low-coverage (`0.1×–1.0×`)
noisy ancient shotgun genomes. Following the gated workflow of
[Study 84](../84_diploid_phase_gate/README.md), **Phase 0** runs entirely on
publicly archived `1000 Genomes Phase 3` GRCh37 whole-genome data already cached
on the compute host (`0 GB` download) to test three explicit hypotheses and
evaluate a pre-registered **Phase-1 GO/NO-GO gate** before downloading any
multi-gigabyte ancient shotgun BAM cohorts:

1. **Escaping the `1240K` pinhole:** Does moving from `1240K` rare transversions
   to dense whole-genome rare transversions rescue recall on modern WGS and
   `0.1×–1.0×` noisy shotgun reads while retaining multi-marker error immunity?
2. **Block grouping vs. dense single rare SNPs and anchor phasing:** On dense
   WGS, does per-anchor `0.50 cM` multi-site block scoring beat unclustered
   dense single rare transversions under realistic ancient error (`0.5%–1.0%`)
   and isolated batch artifacts (`0.5%` sites with `25%` bias)—and do unphased
   diploid anchors retain most of the performance of oracle phased
   single-chromosome anchors (avoiding [Study 84](../84_diploid_phase_gate/README.md)'s
   donor-dependent phasing wall)?
3. **Hard biological ceilings:** How sharply do (a) the "handful of anchors"
   sampling ceiling (`K ∈ {1, 2, 4, 8, 16}`), (b) recombination time depth
   (`g ∈ {10, 25, 50, 100, 200}` generations, mean tract length `10 → 0.5 cM`),
   and (c) deep-time sister-population sharing (`PEL` anchors firing on held-out
   `CHB` East Asians) bound real-world yield—and how much does a founder
   bottleneck relax the sampling ceiling relative to a large diffuse source?

## Pinned public inputs (`0 GB` download)

All Phase-0 inputs are public GRCh37 `1000 Genomes Phase 3` archives
(`doi:10.1038/nature15393`) passed via CLI flags / environment variables
(`$G1K_DIR`, `$SITES_1240K_DIR`, `$PED_FILE`) with exact SHA-256 checksums
verified before extraction and recorded in [outputs/inputs.tsv](outputs/inputs.tsv):

| Input | Span / count | SHA-256 |
|---|---:|---|
| `ALL.chr19.biallelic_snps.bcf` | `1,751,878` SNPs, `2,504` genomes | `629917ff43db87e7b162fe8333b251946d46ba1b177d68bd961556d7f788b5bd` |
| `ALL.chr20.biallelic_snps.bcf` | `1,739,315` SNPs, `2,504` genomes | `f0c458531f5c7394f6e1002cbc0d800597df61c973c38cbd449b9d04ed947363` |
| `ALL.chr21.biallelic_snps.bcf` | `1,054,447` SNPs, `2,504` genomes | `1c9564f5f78d435022140cabacceed9b9bad498655c51cef807b1aa84785d556` |
| `ALL.chr22.biallelic_snps.bcf` | `1,055,454` SNPs, `2,504` genomes | `23f83a9b69f292a670dc1241b71a69b02281a8c8f877cd6822fd6b817909fafc` |
| `chr19.b37.gmap.gz` | `107.73 cM` (`59.1 Mb`) | `0b65ee0a458192a3040ef834613171cc8ab108f56ad4e79b0f938c915975b790` |
| `chr20.b37.gmap.gz` | `108.27 cM` (`62.9 Mb`) | `b2b682dfc71f41bf0434267588839b896913ac398de776c0dc0edc581f7e1589` |
| `chr21.b37.gmap.gz` | `62.79 cM` (`37.2 Mb`) | `dd01b70d5b58404ae5e7cec1f14229bd9d2c33503f32262c6a9b7dc88d287998` |
| `chr22.b37.gmap.gz` | `74.11 cM` (`35.2 Mb`) | `75b0026033139f7c2515eda80c330d93d1eb728374a31e0a713589c0d413b24f` |
| `sites_1240k_chr19.tsv` | `18,459` `1240K` sites | `cf85a0f388cc99f92fc33bc1086bf13aaa3f92a24da6f115e6aa3b1e6219d047` |
| `sites_1240k_chr20.tsv` | `29,078` `1240K` sites | `2dc3e452558f81b02dba570fa2a63d3721dfbc407748c228d3d76a4f7cc976bd` |
| `sites_1240k_chr21.tsv` | `16,038` `1240K` sites | `806e43e9edd9fbd05cca999ad8d79386b4c043aefef977e744d3566df2c49245` |
| `sites_1240k_chr22.tsv` | `15,801` `1240K` sites | `3130ea97ee75722f25a3cdec1f2eb4064ab7a16d6c1168478f1d16acd5bfb88e` |
| `g1k_3202_ped.txt` | `2,504 / 2,504` matched, `0` PO pairs | `4e164b717433fc9bfc16e29b20e5b4659b4216185b3275322d421fe3d323c132` |

Total physical span across `chr19–22` is `352.90 cM` (`5,601,094` biallelic
WGS SNPs; `79,376` `1240K` capture sites).

## Site filters, structural masks, and duplicate guard

1. **Biallelic SNPs and allele orientation:** Retain biallelic SNPs (`REF, ALT ∈ {A, C, G, T}`, `REF != ALT`) with `AC_global >= 2` (`<= 5,006`). For every regime, polarize each site so the minor allele is strictly the allele with lower frequency in that regime's outgroup reference (`AF_bg <= 0.50`).
2. **Transversion gating:** Primary anchor discovery and scoring use strictly **transversions** (`A↔C, A↔T, G↔C, G↔T`). Sensitivity checks verify strand-unambiguous transversions (`A↔C, G↔T`), while transitions (`A↔G, C↔T`) are reserved strictly for the `deam_5%` `UDG = minus` damage negative control (`CTRL_NEG_TRANSITION_DAMAGE`).
3. **Structural and low-recombination masks (matching Studies 73 and 86):** Exclude GRCh37 pericentromeric intervals (`chr19: 24.4–28.7 Mb`, `chr20: 26.1–29.9 Mb`, `chr21: 10.9–14.3 Mb`, `chr22: 14.4–17.9 Mb`) and any `1 Mb` interval whose map-measured recombination rate on `chr{c}.b37.gmap.gz` is `< 0.20 cM/Mb`.
4. **Cross-split cryptic-kinship guard:** Before scoring, compute pairwise IBS on `1240K` common transversions across all pairs straddling `(anchor_pool, target_test, bg_ref, ctrl_test)` inside each regime and verify zero duplicate genomes and zero first/second-degree cross-split relatives (`outputs/cohort_qc.tsv`). Any unexpected close relative across splits is dropped from the test split and logged before scoring.

## Three zero-leakage demographic regimes

Every individual in `1000G Phase 3` is assigned deterministically (by lexical
`SampleID` ordering within each population) to **at most one role** within each
regime.

### Regime 1: Bottlenecked community vs. close continental neighbors (`FIN` vs. `GBR + CEU`)

Tests subtle intra-continental founder ancestry (`F_ST ≈ 0.008`, ~50–100 gen bottleneck):

- **Anchors (`FIN_anchors`, `48` people):** Partitioned into `3` strictly disjoint `16`-person anchor draws (`draw 0..2`), each evaluated at nested prefixes `K ∈ {1, 2, 4, 8, 16}`.
- **Held-out targets (`FIN_test`, `40` people):** Strictly disjoint from all `48` anchors (`11` remaining `FIN` unused).
- **Outgroup reference (`EUR_bg_ref`, `90` people):** `45 GBR + 45 CEU` (`180` chromosomes) defining outgroup allele frequencies (`AF_bg <= 0.005`, i.e., `<= 1 / 180` alt copies; sensitivity logged at `AF_bg == 0` and `AF_bg <= 0.01`).
- **Held-out negative controls (`EUR_ctrl`, `100` people):** `46 GBR + 54 CEU`, strictly disjoint from `EUR_bg_ref`.
- **Locus ground truth:** Exact phased shared haplotype segments (`>= 0.5 cM`, stratified into `0.5–1.5`, `1.5–4.0`, and `>= 4.0 cM`) between the `K` anchors and every `FIN_test` and `EUR_ctrl` genome, called directly on the phased common WGS SNP scaffold (`MAF >= 5%`, allowing `<= 1` genotyping mismatch per `2,000` sites to avoid phase-switch truncation).

### Regime 2: Bottlenecked ancestral source → real admixed genomes (`PEL` → `PEL / MXL / CLM / PUR` vs. `IBS+TSI`, `YRI`, and `CHB` sister-lineage check)

Directly tests real foreign tracts sitting inside contrasting chromosomes plus
deep-time sister-population spillover:

- **Anchors (`PEL_anchors`, `32` people):** Partitioned into `2` strictly disjoint `16`-person anchor draws (`draw 0..1`), evaluated at nested prefixes `K ∈ {1, 2, 4, 8, 16}`.
- **Disjoint local-ancestry painting reference (`paint_ref`, `80` people):** `20 PEL` + `30 IBS` + `30 YRI`, strictly disjoint from anchors, outgroup reference, and all held-out targets/controls. Paints ground-truth phased Indigenous / European / African ancestry tracts on `MXL`, `CLM`, and `PUR` using a 3-way phased allele-frequency HMM on common `MAF >= 5%` SNPs.
- **Outgroup reference (`NonAMR_bg_ref`):**
  - *Primary (`EUR + AFR`, `387` people = `774` chroms):* `40 IBS + 40 TSI + 45 GBR + 45 CEU + 38 YRI + 99 LWK + 80 ESN` (`AF_bg <= 0.005`).
  - *Secondary (`EUR + AFR + EAS`, `+157` people):* adds `53 CHB + 104 JPT` to quantify the trade-off between suppressing `CHB` pre-Beringian spillover and retaining `PEL`/`CLM`/`PUR` recall.
- **Held-out targets (`295` people):** `33 PEL_test` + `64 MXL` + `94 CLM` + `104 PUR`.
- **Held-out negative controls (`194` people):** `104 EUR_ctrl` (`37 IBS + 67 TSI`), `40 AFR_ctrl` (`40 YRI`), and **`50 EAS_sister_ctrl` (`50 CHB`)** to measure deep-time (`~20 ka` pre-Beringian) sister-population spillover explicitly.
- **Decomposition of missed tracts:** Every painted Indigenous tract (`>= 0.5 cM`) in `MXL`/`CLM`/`PUR` is tagged by whether it overlaps an exact `>= 0.5 cM` phased IBD segment with at least one of the `K` anchors (`in_anchor_ibd`) versus carrying a genuine Indigenous haplotype absent from the `K` anchors (`sampling_miss`), cleanly separating technical dropout from the sampling ceiling.

### Regime 3: Controlled time-depth (`10–200` gen) and founder-bottleneck mosaic titration (`CHB/JPT` → `GBR/CEU`, `α = 10%`)

Provides exact ground-truth tract coordinates down to `0.25–0.5 cM` across five
admixture depths (`g ∈ {10, 25, 50, 100, 200}` generations, mean tract length
`10.0, 4.0, 2.0, 1.0, 0.5 cM`) and two contrasting source demographies:

- **Disjoint `1000G` pools:**
  - `EAS_source` (`103 CHB + 104 JPT = 207` people): `48` anchor pool (`3` disjoint `16`-person draws for `Diffuse_EAS`), `60` disjoint mosaic source donors, `99` unused.
  - `EUR_host` (`91 GBR + 99 CEU = 190` people): `70` `EUR_bg_ref` (`35 GBR + 35 CEU`, `AF_bg <= 0.005`), `60` admixed hosts (`α = 10%` single-copy foreign tracts pasted from `EAS_source` via exact exponential recombination on `chr19–22.b37.gmap.gz`), `60` pure `0%` negative controls.
- **Two source demographies (exact same `g` and `α = 10%`):**
  1. **`Diffuse_EAS`:** `K ∈ {1, 2, 4, 8, 16}` anchors drawn from `EAS_anchor_pool`, completely disjoint from the `60` `EAS` mosaic source donors (`N_e ~ 10,000`).
  2. **`Bottlenecked_Founder` (`N_f = 20` founder chromosomes):** Draw `10` diploid founders (`20` haplotypes) from `EAS_source`, evolve a closed diploid population of size `N_e = 50` (`100` haplotypes) forward for `10` generations with exact map recombination (`chr19–22`), then sample `K ∈ {1, 2, 4, 8, 16}` deep anchors from generation `10` and independently sample disjoint individuals from generation `10` as the foreign tract donors into `GBR/CEU` (`g ∈ {10, 25, 50, 100, 200}`). Directly quantifies how a founder bottleneck shifts the `K`-anchor sampling ceiling.

## Read-level ancient shotgun simulation and error ladder

Applied identically to every marker set (`1240K` and full `WGS`) for each target
and negative-control genome using deterministic per-sample seeded RNG streams:

- **Depths:** `modern_diploid` (exact diploid calls `0, 1, 2`), plus Poisson
  shotgun read depths `λ ∈ {1.0×, 0.5×, 0.25×, 0.1×}` (`D_j ~ Poisson(λ)`
  independent reads sampled uniformly from the two true chromosome copies at
  site `j`).
- **Noise modes:**
  1. `clean`: `0.0%` read error.
  2. `err_0.5%`: `0.5%` symmetric per-read allele flip (`Q23`).
  3. `err_1.0%`: `1.0%` symmetric per-read allele flip (`Q20`).
  4. `batch_0.5%`: fixed deterministic `0.5%` of all polymorphic sites receive
     a `25%` alt-allele mismapping error bias on every read covering them
     (testing single-site mapping/paralog artifacts).
  5. `deam_5%` (control only): `5.0%` `C→T` and `G→A` read conversion applied
     on transitions + transversions to verify transversion gating.

## Competing methods and scoring equations

Each chromosome `chr19–22` is partitioned into contiguous non-overlapping
`0.50 cM` genomic blocks (`~706` blocks total; sensitivity check at `0.25 cM`
on `chr22` and Regime 3 `g = 100–200`). For each site `j` carried by an anchor
and passing `AF_bg <= 0.005`, let $\hat{p}_{0,j} = (AC_{bg,j} + 0.5)/(AN_{bg,j} + 1)$
be the smoothed outgroup minor allele frequency and $e_0 = 0.005$ the fixed
nominal read error rate. Given `(alt_reads = a_j, total_reads = d_j)` in a
target genome (or exact diploid dosage `g_j ∈ {0, 1, 2}` for `modern_diploid`):

- Under $H_0$ (outgroup background): the read minor-allele probability is
  $q_{0,j} = \hat{p}_{0,j}(1 - e_0) + (1 - \hat{p}_{0,j})e_0$ (diploid carrier
  probability $2\hat{p}_{0,j} - \hat{p}_{0,j}^2$ for `modern_diploid`).
- Under $H_1$ (target shares one physical copy of the anchor haplotype carrying
  minor allele `j`): the target is at least heterozygous at `j`, giving read
  minor-allele probability $q_{1,j} = 0.5(1 - e_0) + 0.5 e_0 = 0.5$ (and `1 - e_0`
  for `modern_diploid` carrier indicator `g_j >= 1`, `e_0` for `g_j == 0`).
- Per-site read log-likelihood ratio:
  $$\ell_j = a_j \log\!\frac{q_{1,j}}{q_{0,j}} + (d_j - a_j) \log\!\frac{1 - q_{1,j}}{1 - q_{0,j}}.$$
  Note that a site with `0` reads contributes `0`, a site with reference-only
  reads (`a_j = 0, d_j > 0`) contributes a calibrated negative penalty
  $d_j \log((1 - q_{1,j})/(1 - q_{0,j})) \approx -0.69 d_j$, and a site with a
  minor read contributes $\approx +4.6$ nats (capped smoothly by `e_0 = 0.005`!).

We benchmark **seven** scorers head-to-head on identical reads:

1. **`1240K_SingleRareTV`:** Maximum single-site $\ell_j$ inside each `0.50 cM`
   block (for localization) and sum of positive rare-TV $\ell_j$ across `chr19–22`
   (for person classification), restricted to the `79,376` `1240K` sites.
2. **`1240K_BlockAnchor`:** Per-anchor `0.50 cM` block score
   $\max_{a=1..K} \sum_{j \in b \cap S_a} \ell_j$ restricted to `1240K` rare
   TVs, gated on `>= 2` distinct anchor-carried sites with `a_j >= 1` inside
   block `b` (`Hard2`; also logging unconstrained `Soft`).
3. **`WGS_SingleRareTV`:** All dense WGS anchor rare TVs (`AF_bg <= 0.005`),
   scored site-by-site (`max_j \ell_j` per `0.50 cM` block for localization;
   sum across `chr19–22` for person classification).
4. **`WGS_Anchor_Unphased` (Primary candidate, zero phasing needed):** For each
   unphased diploid anchor `a ∈ {1..K}`, sum $\ell_j$ over anchor `a`'s rare
   TVs in block `b` (`S_{a,b}`, requiring `|S_{a,b}| >= 3`), gate on **`n_hit >= 2`**
   distinct minor-read sites matching *that same anchor `a`* (`Hard2`; plus
   `Hard3` requiring `n_hit >= 3` and `Soft` unconstrained), and take
   $\max_{a=1..K}$ across the `K` anchors.
5. **`WGS_Anchor_Phased` (Oracle ROH/trio-phased benchmark):** Identical to
   `WGS_Anchor_Unphased`, except each anchor's two phased haplotypes are scored
   independently (`max_{h=1..2K}`), directly measuring whether anchor phasing
   is required.
6. **`WGS_Anchor_Pool` & `WGS_Anchor_Shared2` (Ablations):** Pooling all `K`
   anchors' rare TVs into one union list per block (`Pool`), and keeping only
   rare TVs shared by `>= 2` distinct anchors (`Shared2`, for `K >= 4`).
7. **`1240K_CommonTV_Global` (Whole-region ancestry baseline):** Common
   `1240K` transversions (`MAF >= 5%` in `bg_ref`) scored by out-of-sample
   allele-frequency log-likelihood (`anchor_pool` vs. `bg_ref`) on the exact
   same simulated reads (person-level comparison against `WGS_Anchor_MultiChr`
   partial-survival block sum across `chr19–22`).

## Pre-registered controls and Phase-1 GO/NO-GO gate

### Mandatory controls (`outputs/controls.tsv`)

1. **`CTRL_POS_SELF_THIN`:** Thinning anchors themselves to `0.25×` and `0.5×`
   clean shotgun recovers `>= 80%` of their own dense `0.50 cM` blocks
   (`m >= 4` rare TVs) at `<= 1%` false block rate.
2. **`CTRL_POS_LONG_TRACTS`:** On clean `modern_diploid` in Regime 3 (`g = 10`
   gen, `Bottlenecked_Founder`, `K = 8`), `WGS_Anchor_Unphased` achieves
   `>= 0.85` tract AUPRC and exceeds `1240K_BlockAnchor` recall at `<= 5%` FDR.
3. **`CTRL_NEG_PERM`:** Permuting target vs. control labels collapses person
   AUC to `[0.42, 0.58]` and collapses locus `<= 5%` FDR recall to `<= 2%`.
4. **`CTRL_NEG_SISTER_SPILLOVER` (Diagnostic meter):** Logs the `PEL`-anchor
   false-positive rate on `50` held-out `CHB` East Asians under both `EUR+AFR`
   and `EUR+AFR+EAS` outgroups.
5. **`CTRL_NEG_TRANSITION_DAMAGE`:** Under `deam_5%` (`5%` `C→T / G→A`),
   transversion-gated `WGS_Anchor_Unphased` changes locus false-positive rate by
   `<= 0.5 pp` (`0.00%` expected), whereas transition-inclusive scoring inflates
   control hits.

### Phase-1 GO / NO-GO gate (`outputs/decision.tsv`)

Evaluating at realistic ancient shotgun depth (`0.25×`, `err_0.5%`, `K = 8`
anchors, `WGS_Anchor_Unphased` `Hard2` vs. competitors, with 95% paired
bootstrap confidence intervals across targets and anchor-draw ranges):

- **Gate G1 (Breaks `1240K` pinhole):** `WGS_Anchor_Unphased` lifts `0.50 cM`
  true-tract recall at `<= 5%` empirical locus FDR by `>= +20.0 pp` (or `>= 3×`
  where `1240K` recall `< 10%`) over `1240K_BlockAnchor` with 95% CI lower bound
  `> 0` in at least two of the three regimes (`FIN`, `PEL→AMR`, `EAS→EUR`
  `g = 25–50`).
- **Gate G2 (Multi-marker error immunity over dense single rare TVs):** Under
  both `err_0.5%` and `err_1.0%` (plus `batch_0.5%`) at `0.25×–0.5×`,
  `WGS_Anchor_Unphased` beats `WGS_SingleRareTV` by `>= +15.0 pp` in `<= 5%`
  locus-FDR tract recall (or `>= +0.15` locus AUPRC) in the distinct/admixed
  regimes.
- **Gate G3 (Usable yield above sampling ceiling without donor-dependent
  phasing):** At `K = 4–8` anchors on `0.25×` `err_0.5%` shotgun,
  `WGS_Anchor_Unphased` achieves `>= 25%` person-level target sensitivity at
  `<= 5%` control FPR in at least one real regime (`FIN` vs. `GBR/CEU` or
  `CLM/PUR` vs. `IBS/TSI`) **and** retains `>= 80%` of `WGS_Anchor_Phased`'s
  tract AUPRC (`Unphased / Phased >= 0.80`).

Verdicts: `GO_FULL` (G1, G2, G3 pass across both bottleneck and admixed regimes),
`GO_DISTINCT_ONLY` (G1, G2, G3 pass in admixed/bottlenecked-distinct regimes
while subtle intra-continental `FIN` stays below G3), or `NO_GO` (any of G1–G3
fails). Phase 1 real ancient shotgun BAM acquisition will not start until Phase 0
passes and exact ENA/SRA download sizes and compute estimates are approved.

## Verification, determinism, and execution policy

- Synthetic unit tests (`test_wgs_anchors.py`) verify BCF CSR unpacking,
  structural masking, exact read-LLR physics, per-anchor vs. pooled scoring,
  exact phased IBD segment detection, and transition damage isolation before
  running on real data.
- A `< 30 s` scaling pilot on `chr22` measures extraction speed, RAM, and
  per-chromosome runtime before running all four chromosomes `chr19–22`.
- Full Phase-0 execution runs on `geekom` at `nice -n 15` (`<= 16` threads,
  `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` per worker) and is replayed at a
  different worker count (`8` vs. `4` workers) to verify byte-identical TSV
  outputs (`cmp` exit `0`).
- Standalone offline stdlib verifier (`verify.py`) checks input digests,
  table checksums, control outcomes, gate logic, and absence of private paths.

## Pilot diagnostic addendum (`chr22` scaling pilot, prior to full `chr19–22` scoring)

The pre-registered `chr22` scaling pilot (`15.7 s`, `214 MB` max RSS, `1,055,454`
biallelic SNPs extracted in `6.1 s`) surfaced two calibration defects and one
physical ceiling before opening the full `chr19–22` evaluation; all three Phase-1
gate thresholds (`G1`, `G2`, `G3`) remain strictly unchanged:

1. **Unshared-chromosome cancellation under `modern_diploid` `w_ref`:** Penalizing
   unmatched anchor alleles at `-5.29` nats (`q1 = 0.995`) inside an unphased
   `0.50 cM` anchor block cancelled genuine matches on the shared chromosome
   copy (`R3_Bot_g10` clean modern recall collapsed to `3.4%`). Switching
   multi-site `Hard2`/`Hard3` block scorers to positive-hit log-rarity
   accumulation (with marginalized `q1 = 0.50*(1-e0) + 0.50*q0` on diploid and
   `0.25 + 0.50*q0` on shotgun; retaining full `w_ref`-penalized LLR in `Soft`)
   restored `R3_Bot_g10` `0.50 cM` `TV`-only recall `9×` (`3.4% -> 30.3%`).
2. **Small European outgroup (`N = 70–90`) leakage:** Screening Regimes 1 and 3
   against only `70–90` `GBR+CEU` left `~0.5%–1.5%` European haplotypes inside
   anchor lists. Adding the disjoint `IBS + TSI` Europeans (`304` total in
   Regime 1, `284` in Regime 3; zero overlap with test controls) aligns
   outgroup size with Regime 2 (`387`).
3. **Molecular-clock density ceiling on `0.50 cM` transversions:** Real `1000G`
   `chr22` chromosomes carry only `0.59` (`FIN`), `1.14` (`PEL`), and `2.03`
   (`EAS`) outgroup-rare (`<= 0.5%`) transversions per single haplotype per
   `0.50 cM` block (`5.0%`–`23.8%` of haplotypes reach `>= 3` rare TVs). To
   quantify this biological ceiling alongside the locked `0.50 cM` `TV`-only
   gates, full `chr19–22` scoring adds a pre-registered `density_census.tsv`
   and sensitivity scans across wider blocks (`1.0 cM`, `2.0 cM`) and
   transition-inclusive (`TV+TS`, modeling `UDG = plus` / modern WGS) anchors,
   plus verifying `CTRL_POS_LONG_TRACTS` on both `0.50 cM` `TV` and `2.0 cM`
   `TV+TS` (`>= 0.85` AUPRC sanity check) and `CTRL_POS_SELF_THIN` against the
   exact analytical Poisson-binomial curve (`±8 pp`).
4. **Evaluator boundary parity and signed baseline calibration (post-run audit):**
   Two scorer-independent evaluation bugs surfaced during output auditing and
   were fixed cleanly before final reporting: (a) `tpr_at_fpr` now permits
   negative decision thresholds for the signed `1240K_CommonTV_Global` LLR
   baseline (preventing artificial truncation of its `TPR@5%FPR` when both
   groups have negative LLRs), and (b) Regime 3 excludes partial-overlap tract
   boundary blocks (`0 < foreign_cov < 0.50`) from the pure-host negative
   denominator (`pure_host_blk_mask = (cov == 0.0)`), matching Regime 2's
   `[0.20, 0.80]` boundary buffer so genuine foreign hits on boundary edges do
   not inflate locus FDR. All gate thresholds (`G1–G3`) remain unchanged.

