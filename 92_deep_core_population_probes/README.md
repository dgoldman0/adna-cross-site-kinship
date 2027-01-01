# Study 92 — Probing Deep Out-of-Africa Predictive Cores Across Early Eurasian Branches, Sparse Pedigrees, and Regional-Descent Calibration

**Even widely shared chromosome blocks vary sharply in frequency among ancient populations.** At `30` of the `31` loci examined here, the frequency rankings of eight early population groups in the catalog correlated positively with the rankings in held-out families. Genetic drift during population bottlenecks could have contributed to those differences. The blocks themselves tend to lie in pockets of low recombination, where the alleles have a better chance of passing together from one generation to the next.

Within a family, even a widely distributed block can distinguish which parent likely passed it on. Requiring several alleles to agree yielded slightly fewer parental assignments than using the most enriched single variant. The advantage appeared in trios where both parents tested negative. With `2%` simulated allele flips, children tested positive in `0.52%` of those comparisons with the full blocks, against `3.83%` with single variants.

The persistence that makes these blocks useful in families complicates the search for regional ancestry. All `31` loci passed a screen for four millennia of persistence in West Eurasia, including blocks also common in sub-Saharan Africa. Comparing them with regional markers in imputed genomes requires particular care because the archive supplies measurements at only `4` of `29` regional loci.

![Study 92 four-panel summary of Probes 1–3](figures/deep_core_probes.png)

*Figure 1. Summary of all three pre-registered probes on the `31` representative loci classified as deep (`43` definitions) from [Study 91](../91_mini_y_population_triage/README.md). **A:** Held-out two-copy EM frequencies (`pi_EM`, %) across `SubSaharan_Africa` and eight early non-African branches for `12` representative independent loci spanning hunter-gatherer, early Anatolian/Caucasus farmer, and East Asian/American survival guilds. **B1–B2:** Observed vs. span- and local-rate-matched null internal recombination rates (`1,000` draws) and flanking allele-agreement excess over `5–10 cM` baselines outside the core. **C1–C2** compare the number of parental labels and inconsistencies in 140 trios against one constituent variant selected for enrichment, including simulated errors over 20 seeds. **D1–D2** show agreement with existing regional classifications and the fraction of all representatives with a match. The [coverage recount](#imputation-coverage) separates measurable loci from the full inventory.*

---

## Study Design, Cohort Counts, and Pre-Registered Controls

[Study 91](../91_mini_y_population_triage/README.md) classified `43/47` ancient-predictive multi-marker cores admitted by `Genetic Pattern Atlas` (`MINI_Y_SURVEY.md`) as `deep_ooa_or_pre_lgm` on the evidence of broad sharing with sub-Saharan Africa, occurrence before `18,000 BCE`, or both. The study compared those cores with the `4` other admitted cores (`3` pan-continental diffuse, `1` regional Pacific marker) and `58/67` diploid-resolved regional pair extensions (`regional_lineage_marker`). Because overlapping core definitions share markers and carriers, all three probes pre-registered in [DESIGN.md](DESIGN.md) evaluate both the full definition sets (`43` deep cores, `58` regional extensions) and greedy `100 kb`-merged independent genomic loci (`31` independent deep loci, `29` independent regional extension loci), alongside Study 73's `123` Tier-1 regional markers ([Study 73](../73_regional_lineage_markers/README.md)) and `31` single constituent transversions selected by maximum fitted enrichment (`best_single_snp_indep`). Full coordinates and annotations are tracked in [outputs/locus_inventory.tsv](outputs/locus_inventory.tsv).

All scoring runs read-only against the pinned complete 45-panel bundle (`merge_manifest.tsv` SHA-256 `8baa81f0...`), `genetic-networks` release `5b5f6c49...`, and frozen `atlas-catalog` store `91f503e7...` (`outputs/inputs.tsv`), using `adaptive-kinship 0.5.0`, `genetic-kinship 0.2.6`, `genetic-network-discovery 0.9.0`, and `pattern-atlas 0.1.0`. Seven of the eight recorded control checks pass directly:

- **Zero pedigree leakage (`ctrl_pedigree_zero_leakage = true`):** Exact reproduction of [Study 74](../74_pedigree_pattern_transmission/README.md)'s held-out graph (`621` directed parent–child pairs, `0` in `catalog`; `140` sex-resolved mother–father trios across `86` couples; `445` full-sibling pairs; `18,503` same-site unrelated controls).
- **Mendelian ordering & `UDG = minus` stability (`ctrl_mendelian_order_deep43 = true`, `ctrl_udg_minus_no_inflation = true`):** Strict monotonicity `T_0 < UNREL_cond < T_1 < T_2` on both `43` cores and `31` independent loci, with `T_0` on `UDG = minus` trios (`1/367 = 0.27%`) no higher than on repaired trios (`12/2,134 = 0.56%`).
- **Sex-symmetry diagnostic (`ctrl_mendelian_sex_symmetry_diff10 = false`; Fisher tests `true`):** On the overlapping `deep43_all` tally, the raw paternal–maternal gap `|34/84 - 23/89| = |0.4048 - 0.2584| = 0.1463` exceeded the heuristic `0.10` cutoff due to overlapping core copies (`two-sided Fisher p = 0.0521`). On the `31` deduplicated independent loci, paternal and maternal transmission satisfy both the `<= 0.10` bound (`|20/54 - 20/72| = |0.3704 - 0.2778| = 0.0926`) and exact Fisher symmetry (`p = 0.3342`). Both exact Fisher controls pass, and the raw `diff10` flag is preserved transparently in [outputs/probe_summary.json](outputs/probe_summary.json).
- **Null cold-spot & cascade controls (`ctrl_coldspot_self_null = true`, `ctrl_cascade_r6_anchor = true`):** Self-matched random `markers.snp` intervals yield empirical `p = 0.495` (deep) and `0.317` (regional); full rule `R6` aligns exactly (`0/43` deep, `58/58` regional extensions, `123/123` Study 73 Tier-1).

---

## Probe 1: Early-Branch Survival, Recombination Cold Spots, and Flanking Width

### 1a. Reproducible branch-specific retention without uniform Basal-Eurasian enrichment

Estimating frozen-theta two-copy EM frequencies (`pi_EM`) independently on `catalog` (`8,273` people) and strictly held-out family representatives (`heldout_all`, `3,915` people) across eight mutually exclusive early non-African branches (`Europe_Paleo_Meso_HG`, `Anatolia_Levant_Iran_Early`, `Europe_Neolithic_CA`, `Steppe_Pontic_Volga_BA`, `South_Caucasus_Early`, `Siberia_Early`, `East_SE_Asia_Early`, `Americas_All`) shows consistent locus-specific sorting ([outputs/probe1_branch_profiles.tsv](outputs/probe1_branch_profiles.tsv)). Across the `31` independent deep loci, `30/31` display positive `catalog`-vs.-held-out Spearman rank correlation (median `rho = +0.7143`, mean `+0.6598`, one-sided Wilcoxon `p = 1.0e-6`).

Survival does not tilt uniformly toward Basal-Eurasian or hunter-gatherer ancestry. Paired contrasts across the `31` independent loci show no aggregate offset between `Anatolia_Levant_Iran_Early` and `Europe_Paleo_Meso_HG` (`catalog` median `-0.0024`, `p = 0.468`; held-out median `-0.0019`, `p = 0.650`) and no aggregate offset between `Europe_Paleo_Meso_HG` and `Steppe_Pontic_Volga_BA` (`p = 0.176` `catalog`, `0.262` held-out). Instead, held-out peak early non-African frequencies split evenly across branches (`7` `Europe_Paleo_Meso_HG`, `7` `Anatolia_Levant_Iran_Early`, `7` `East_SE_Asia_Early`, `7` `Americas_All`, `3` `South_Caucasus_Early`), producing sharply contrasting survival guilds:

| Survival guild | Representative independent locus | `cat` vs. `held` `rho` | Held-out `SSA` | Held-out `Eur HG` | Held-out `Anat/Lev` | Held-out `Eur Neo` | Held-out `S. Cauc` | Held-out `E/SE Asia` | Held-out `Americas` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Hunter-gatherer | `core_8873483ad3124a05ece9` (`chr2:53.9 Mb`) | `0.714` | `30.5%` | `17.7%` | `2.2%` | `7.4%` | `1.6%` | `0.0%` | `0.0%` |
| Hunter-gatherer | `core_6bc79d10f8a977f55fb8` (`chr9:0.55 Mb`) | `0.905` | `7.4%` | `9.8%` | `0.0%` | `5.8%` | `1.9%` | `0.0%` | `0.0%` |
| Hunter-gatherer | `core_6de54c3ade99af5dc354` (`chr10:26.2 Mb`) | `0.786` | `8.9%` | `10.4%` | `0.0%` | `2.7%` | `0.0%` | `0.0%` | `0.3%` |
| Hunter-gatherer | `core_0fd7f064377a0328f7c5` (`chr20:3.4 Mb`) | `0.905` | `6.6%` | `8.5%` | `0.0%` | `4.2%` | `0.0%` | `1.3%` | `0.0%` |
| Early farmer / Caucasus | `core_ad922023da8c5c090b57` (`chr5:159.0 Mb`) | `0.905` | `0.9%` | `0.6%` | `14.7%` | `4.4%` | `7.5%` | `2.7%` | `0.0%` |
| Early farmer / Caucasus | `core_16affd1c0a507a092d2c` (`chr2:118.4 Mb`) | `0.929` | `8.4%` | `3.1%` | `10.8%` | `5.9%` | `12.5%` | `0.0%` | `0.0%` |
| Early farmer / Caucasus | `core_f4cef619e449c083c9a2` (`chr20:40.6 Mb`) | `0.857` | `6.2%` | `3.7%` | `9.5%` | `8.6%` | `13.4%` | `0.0%` | `0.0%` |
| Early farmer / Caucasus | `core_e7d3be93c41f90cc7e92` (`chr8:132.6 Mb`, Buffa) | `0.905` | `13.7%` | `0.6%` | `8.5%` | `6.8%` | `3.1%` | `0.0%` | `0.0%` |
| East Asia / Americas | `core_ec04b46b4744ae779117` (`chr3:31.5 Mb`) | `0.810` | `16.9%` | `0.0%` | `0.0%` | `0.0%` | `0.0%` | `28.2%` | `13.8%` |
| East Asia / Americas | `core_172027039b9131e9b91f` (`chr2:130.0 Mb`) | `0.619` | `0.0%` | `0.2%` | `0.0%` | `0.5%` | `1.9%` | `12.6%` | `23.5%` |
| East Asia / Americas | `core_87c727c86ad159491e86` (`chr3:4.6 Mb`) | `0.976` | `0.0%` | `4.6%` | `0.0%` | `0.9%` | `0.0%` | `9.2%` | `0.4%` |

Notably, `core_e7d3be93c41f90cc7e92` (`chr8:132.6 Mb`, carried diploid in Eneolithic Sicilian `I3123` from Buffa) reaches `9.3%` `catalog` / `8.5%` held-out in early Anatolian/Levantine farmers and `6.3%` / `6.8%` in Neolithic Europe while dropping to `0.6%` held-out in European hunter-gatherers and `0.0%` in East Asia and Siberia (`rho = 0.905`). The core was also present in the Bronze Age steppe group (`1.9%` held-out). Its higher frequency among early farmers makes that association informative at the population level while leaving the ancestry of `I3123`'s particular copy open.

### 1b–1d. Fine-scale recombination cold spots, zero sweep overlap, and flanking decay

Comparing internal recombination rates against `1,000` random contiguous transversion intervals matched on chromosome, megabase `local_cM/Mb` quintile, and physical span (`±15%`) tests whether these blocks fall in regions where recombination is unusually infrequent ([outputs/probe1_coldspot_and_sweeps.tsv](outputs/probe1_coldspot_and_sweeps.tsv)):

- **Fine-scale recombination suppression:** Median internal `cluster_cM/Mb` across the `31` independent deep loci is `0.3682 cM/Mb` vs. `1.1723 cM/Mb` in the span- and local-rate-matched null (`3.2×` lower, empirical `p = 0.001`; mean `0.7872` vs. `2.2089 cM/Mb`, `p = 0.001`). Nearly two-thirds (`20/31 = 64.5%`) sit below `0.50 cM/Mb`, compared with `25.3%` in the matched null (`p = 0.001`), yielding a median genetic width of `0.0105 cM` (null `0.0261 cM`, `p = 0.012`). Regional extensions (`29` independent loci) show milder suppression (`0.7678` vs. `1.0833 cM/Mb`, `p = 0.019`; `10/29 = 34.5%` below `0.50 cM/Mb`) and are `27×` wider genetically (`0.2857 cM`).
- **Zero overlap with canonical selection or archaic introgression loci:** Against the `88` selection and archaic benchmark loci in `SWEEPS.md`, the `31` independent deep loci show `0/31` overlaps at `±100 kb` (matched null mean `0.484`, `p = 1.0`) and `0/31` at `±250 kb` (null mean `0.778`, `p = 1.0`). The matched intervals also averaged fewer than one overlap at either distance, so the absence of overlap is consistent with the local genomic background. The role of selection outside these benchmark regions remains open. By contrast, `1/4` non-deep admitted cores (`core_eed743b26a7000c162da`, `chr2:46.4 Mb`, `pan_continental_diffuse`, East Asian peak) overlaps `EPAS1/TMEM247` at `±250 kb`, and `1/29` regional extension loci (`core_8cdead7a1de53bf280e0`, `chr1:158.6–159.0 Mb`, African peak) overlaps `DARC/ACKR1` at `±250 kb` (`0/29` at `±100 kb`).
- **Flanking allele-agreement decay outside the cold pocket ([outputs/probe1_flanking_decay.tsv](outputs/probe1_flanking_decay.tsv)):** Across held-out cross-continental `SSA × Europe` carrier pairs, excess transversion agreement over distant `5–10 cM` controls (minus ancestry-matched carrier–non-carrier baselines) is absent even in the tightest flanking shell (`0.005–0.05 cM`: `-0.53 ± 0.63 pp`, `6/17` loci positive, `p = 0.785`; `0.05–0.25 cM`: `+0.60 ± 0.52 pp`, `p = 0.232`; `0.25–1.0 cM`: `-0.39 ± 0.32 pp`, `p = 0.890`). Within held-out `Europe × Europe` carrier pairs, modest positive flanking excess appears only inside `0.005–0.05 cM` (`+1.34 ± 0.73 pp`, median `+1.79 pp`, `16/24` loci positive, one-sided Wilcoxon `p = 0.026`) and fades by `0.05–0.25 cM` (`+0.18 ± 0.42 pp`, `p = 0.360`). The contrast fits a history in which recombination progressively separated each core from its flanks.

---

## Probe 2: Held-Out Pedigree Transmission, Parent-of-Origin Labeling, and Error Resistance

Across [Study 74](../74_pedigree_pattern_transmission/README.md)'s held-out pedigree graph (`621` directed parent–child pairs, `140` sex-resolved mother–father trios, `18,503` same-site unrelated pairs), the `31` independent deep loci follow the pseudohaploid Mendelian sampling law (`T_0 = 6/1,828 [0.33%] < U_site = 123/3,656 [3.36%] < UNREL_cond = 1,680/21,635 [7.77%] < T_1 = 40/131 [30.53%] < T_2 = 3/3 [100%]`, `PC_cond = 111/390 [28.46%]`; [outputs/probe2_mendelian_summary.tsv](outputs/probe2_mendelian_summary.tsv), [outputs/probe2_pseudohaploid_curve.tsv](outputs/probe2_pseudohaploid_curve.tsv)).

- **Intra-core transmission stability ([outputs/probe2_fragmentation_bounds.tsv](outputs/probe2_fragmentation_bounds.tsv)):** Across `65` parent–child pairs (`85` on all `43` cores) where the parent carries an exact all-minor haplotype and the child is observed at `>= 2` sites, `17/26` (`65.4%`; `19/30 = 63.3%` on all `43`) children with `>= 1` minor call exhibit mixed minor+major reads—below the analytical unbroken-haplotype heterozygous expectation of `81.6%` (`80.9%` on all `43`, reflecting occasional homozygous carriers; excess-fragmentation `p = 0.987`). Because [run_probes.py](run_probes.py) subtracts that expectation from the upper confidence limit and clips negative differences to zero, the exported `0.0%` upper bound quantifies zero detectable excess mixing under the random-read model rather than establishing a zero physical rate of intra-core breakage.
- **Head-to-head parent-of-origin yield and synthetic error resistance (`140` M+F trios, [outputs/probe2_parent_of_origin_benchmark.tsv](outputs/probe2_parent_of_origin_benchmark.tsv)):**

| Marker set | Loci | Error rate | Unique PO labels | Labels / locus | Trio children (`>=1` label) | `T_0` positive child calls when both parents test negative | Parent dropout share |
|---|---:|---:|---:|---:|---:|---:|---:|
| `deep43_independent_loci` | `31` | `0%` | `40.0` | `1.290` | `36.0/140 (25.7%)` | `6.0/1,774 (0.34%)` | `7.8%` |
| `s73_tier1_123` | `123` | `0%` | `28.0` | `0.228` | `20.0/140 (14.3%)` | `15.0/5,946 (0.25%)` | `22.1%` |
| `reg58_independent_loci` | `29` | `0%` | `2.0` | `0.069` | `1.0/140 (0.7%)` | `0.0/812 (0.00%)` | `0.0%` |
| `best_single_snp_indep` | `31` | `0%` | `45.0` | `1.452` | `37.0/140 (26.4%)` | `30.0/1,552 (1.93%)` | `39.0%` |
| `deep43_independent_loci` | `31` | `1%` (`20` seeds) | `39.1` | `1.260` | `35.1/140 (25.0%)` | `7.0/1,673 (0.42%)` | `8.9%` |
| `best_single_snp_indep` | `31` | `1%` (`20` seeds) | `45.5` | `1.468` | `37.2/140 (26.6%)` | `44.5/1,523 (2.92%)` | `48.1%` |
| `deep43_independent_loci` | `31` | `2%` (`20` seeds) | `37.2` | `1.200` | `32.9/140 (23.5%)` | `8.3/1,582 (0.52%)` | `10.3%` |
| `best_single_snp_indep` | `31` | `2%` (`20` seeds) | `46.5` | `1.498` | `38.3/140 (27.3%)` | `57.3/1,496 (3.83%)` | `53.7%` |

Because deep cores sit at moderate global carrier frequencies (`~3–6%` in Eurasia) while remaining rare enough to avoid frequent two-parent ambiguity (`both_parents` share `3.9%`), the `31` independent deep loci yield `5.7×` more unique parent-of-origin labels per locus than Study 73's `123` Tier-1 regional markers and `18.7×` more per locus than `29` independent regional extensions (`40` labels across `36/140` children from `86` couples). Note one implementation difference relative to [DESIGN.md](DESIGN.md): instead of strict frequency matching, [run_probes.py](run_probes.py) selects the constituent transversion with the largest fitted enrichment ratio (`theta_hap / max(theta_bg, 0.0001)`), benchmarking each multi-marker core against a particularly informative single variant under the parental-labeling eligibility rules in the table above (which differ from the broader Mendelian summary). Against those selected single variants (`45` labels in `37/140` children), requiring multi-marker concordance sacrifices five labels while cutting `T_0` unattributed child calls (`6/1,774 = 0.34%` vs. `30/1,552 = 1.93%` at `0%` error, widening to `0.52%` vs. `3.83%` under `2%` simulated allele flips across `20` seeds) and lowering apparent parent dropout `5.0×–5.2×` (`7.8%–10.3%` vs. `39.0%–53.7%`); because `T_0` inconsistencies can reflect incomplete parental observation rather than misattribution between parents, this contrast measures within-trio consistency rather than directly measuring per-assignment error.

---

## Probe 3: Calibration Benchmark Separating Regional Descent from Deep Persistence

### 3a. Regional classification rules and decoy leakage

Using `deep43` (`43` cores / `31` independent loci) as empirical deep decoys against `reg58` (`58` / `29` independent loci) and `s73_tier1_123` (`123`) quantifies how often abbreviated screening rules leak deep standing blocks ([outputs/probe3_calibration_cascade.tsv](outputs/probe3_calibration_cascade.tsv)). Because [run_probes.py](run_probes.py) reads the existing Study 91 `primary_class` for the anchor rule `R6` and Study 73's `123` Tier-1 states enter with `R4–R6` already satisfied, the `100%`/`0%` `R6` anchor reflects agreement with prior classifications by construction rather than an independent accuracy benchmark, while the intermediate rows (`R1–R5`) isolate which guards drive the assignments:

| Cascade rule | `deep43` all FPR (`n=43`) | `deep43` indep. FPR (`n=31`) | `reg58` all TPR (`n=58`) | `reg58` indep. TPR (`n=29`) | `s73_tier1` TPR (`n=123`) |
|---|---:|---:|---:|---:|---:|
| `R1_naive_we_persistence_4kyr` | `43/43 (100.0%)` | `31/31 (100.0%)` | `34/58 (58.6%)` | `19/29 (65.5%)` | `61/123 (49.6%)` |
| `R2a_naive_europe_ge50pct` | `30/43 (69.8%)` | `22/31 (71.0%)` | `29/58 (50.0%)` | `14/29 (48.3%)` | `32/123 (26.0%)` |
| `R2b_naive_europe_ge70pct` | `11/43 (25.6%)` | `9/31 (29.0%)` | `28/58 (48.3%)` | `13/29 (44.8%)` | `26/123 (21.1%)` |
| `R3_naive_early_to_late_europe` | `43/43 (100.0%)` | `31/31 (100.0%)` | `34/58 (58.6%)` | `19/29 (65.5%)` | `55/123 (44.7%)` |
| `R4_regional_em_no_ooa_no_prelgm` | `20/43 (46.5%)` | `15/31 (48.4%)` | `58/58 (100.0%)` | `29/29 (100.0%)` | `123/123 (100.0%)` |
| `R5_regional_em_plus_prelgm_only` | `7/43 (16.3%)` | `6/31 (19.4%)` | `58/58 (100.0%)` | `29/29 (100.0%)` | `123/123 (100.0%)` |
| `R6_full_calibrated_cascade` *(anchor)* | `0/43 (0.0%)` | `0/31 (0.0%)` | `58/58 (100.0%)` | `29/29 (100.0%)` | `123/123 (100.0%)` |

The intermediate rules show which screening conditions change the most assignments.

1. **Multi-millennial persistence (`R1`, `R3`) and raw regional carrier share (`R2a`, `R2b`) fail as regionality screens:** Every deep decoy (`31/31`) persists `>= 4,000` yr from Neolithic/pre-`3000 BCE` through post-`1 CE` Europe, and `22/31` (`71.0%`) even have `>= 50%` of their confident ancient carriers inside Europe because of sampling density (`9/31 = 29.0%` reach `>= 70%`).
2. **Two-copy EM regional enrichment alone (`R4`) still leaks nearly half of deep decoys (`15/31 = 48.4%`):** Individual blocks classified as deep can rise to `10–28%` in a single Eurasian or American branch. Strict held-out EM enrichment still admits `20/43` (`15/31` independent) deep standing blocks when Step B deep-ancestry guards are switched off.
3. **Paleolithic Eurasian exclusion without African outgroup gating (`R5`) still misses `6/31` (`19.4%`):** Checking ancient Eurasians back before `18,000 BCE` catches `9/15` of the `R4` leaks, yet `6/31` independent deep blocks (`7/43` definitions) pass without an explicit African outgroup gate.

### Imputation coverage

Scoring recovery inside the frozen diploid/imputation archive (`mini_y_diploid.json`, `33` Study 83 `GLIMPSE2`-imputed ancient genomes and `1,399` modern phased donors; [outputs/locus_inventory.tsv](outputs/locus_inventory.tsv), [outputs/probe_summary.json](outputs/probe_summary.json)) requires separating measurable loci from the full `100 kb`-merged inventory (`31` deep representatives from `43` definitions; `29` regional representatives from `58` definitions):

| Group | Any match among all representatives | Measurable representatives | Any match among measurable representatives | Matching person–locus observations |
|---|---:|---:|---:|---:|
| Deep | `16/31` | `18/31` | `16/18` | `47/564` |
| Regional | `0/29` | `4/29` | `0/4` | `0/109` |

Because `13/31` deep and `25/29` regional representatives lack any measurable imputed observation in this archive (and the same individual can contribute across multiple loci), whole-inventory ratios in [probe_summary.json](outputs/probe_summary.json) (`16/31` vs. `0/29`, or `18/43` vs. `1/58` across all definitions including the non-representative Yarnton chromosome 7 extension `core_da16e305f109c0809c19`) combine archive coverage with haplotype sharing rather than measuring imputation accuracy or isolating a pure reference-panel effect; modern phased linkage (`modern_phased == 1`, `18/31` deep vs. `0/29` regional representatives) forms a separate comparison.

To audit the measurable denominators directly from the repository root, point `ATLAS` to `Genetic Pattern Atlas` commit `b90b90377d4677712d65879408fa621631518c24` and `DIPLOID` to its `mini-y-diploid/ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2` directory, then run `PYTHONPATH="$ATLAS" python3 -BS verify_findings.py --diploid "$DIPLOID"` (adding `--export "$NEW_TSV"` to save the per-representative recount). The [cross-study recount](../verify_findings.py) verifies the survey, manifest, and `22` chromosome files, reconciles each representative by identifier, chromosome, and match count, and tallies individuals with measurable data.

---

## Verification, Determinism, and Reproducibility

- **Unit tests:** `python3 -B -m unittest -v test_probes` passes `4/4` tests ([test_probes.py](test_probes.py)).
- **Parallel determinism:** Primary run (`--workers 8`, `45.8 s`) and repeat run (`--workers 4`, `48.0 s`) produced byte-identical SHA-256 hashes across all `10/10` TSVs in `outputs/`.
- **Offline verification:** `python3 -BS verify.py` checks all `10/10` output hashes, `9/9` input SHA-256 pins, `7/7` hard and Fisher controls, reconciled denominators, and zero private paths ([verify.py](verify.py)).
- **Full reproduction:** Run [reproduce.sh](reproduce.sh) with environment variables `DISCOVERY`, `ATLAS`, `REGISTRY`, `STORE`, and `RUN`.

### Tracked Files

- Design & scripts: [DESIGN.md](DESIGN.md), [run_probes.py](run_probes.py), [test_probes.py](test_probes.py), [figure.py](figure.py), [verify.py](verify.py), [reproduce.sh](reproduce.sh)
- Figure: [figures/deep_core_probes.png](figures/deep_core_probes.png), [figures/deep_core_probes.pdf](figures/deep_core_probes.pdf)
- Outputs: [outputs/inputs.tsv](outputs/inputs.tsv), [outputs/locus_inventory.tsv](outputs/locus_inventory.tsv), [outputs/probe1_branch_profiles.tsv](outputs/probe1_branch_profiles.tsv), [outputs/probe1_coldspot_and_sweeps.tsv](outputs/probe1_coldspot_and_sweeps.tsv), [outputs/probe1_flanking_decay.tsv](outputs/probe1_flanking_decay.tsv), [outputs/probe2_mendelian_summary.tsv](outputs/probe2_mendelian_summary.tsv), [outputs/probe2_pseudohaploid_curve.tsv](outputs/probe2_pseudohaploid_curve.tsv), [outputs/probe2_fragmentation_bounds.tsv](outputs/probe2_fragmentation_bounds.tsv), [outputs/probe2_parent_of_origin_benchmark.tsv](outputs/probe2_parent_of_origin_benchmark.tsv), [outputs/probe3_calibration_cascade.tsv](outputs/probe3_calibration_cascade.tsv), [outputs/probe_summary.json](outputs/probe_summary.json)
