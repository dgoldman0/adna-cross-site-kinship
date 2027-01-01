# Study 88. Dense Whole-Genome Anchors for Low-Coverage Shotgun Genomes (Phase 0)

Reading entire chromosomes rather than sparse targeted baits unlocks far more rare variants across a cohort, yet the natural mutation rate still leaves narrow windows too sparse for damage-safe ancient shotgun screening. Because damage-safe substitutions accumulate slowly along any single chromosome copy, low-coverage libraries rarely catch multiple rare markers inside a short block, so our pre-registered gate halted the study before downloading real ancient alignments. Dense anchors break through once windows widen modestly and both major substitution classes can be trusted, a setting open to modern full genomes and repair-treated ancient shotgun libraries. In that regime, requiring multiple concordant alleles inside one anchor block suppresses sporadic background leaks and batch artifacts without needing phased anchors. Even there, a handful of anchors mainly recovers descendants of bottlenecked founding communities rather than broad populations, and each anchor excludes only the reference groups placed in its outgroup, leaving unsampled sister lineages indistinguishable until added to the contrast.

![Four-panel Phase-0 summary comparing rare-allele density per haplotype, locus tract recall across block widths and substitution classes, person-level screening and sister-population spillover, and anchor sampling saturation.](figures/wgs_anchors_phase0.png)

[Download vector figure](figures/wgs_anchors_phase0.pdf) · [Pre-registered design](DESIGN.md) · [Inputs manifest](outputs/inputs.tsv) · [Runtime log](runtime.tsv) · [Reproduction script](reproduce.sh) · [Offline verifier](verify.py)

## Phase-1 Gate Decision and Controls

This study tests whether moving off the `1240K` targeted capture array onto full whole-genome sequencing (`WGS`) rescues multi-marker rare-haplotype ("mini-Y") anchors for scanning modern whole genomes and low-coverage (`0.1×–1.0×`) ancient shotgun genomes. Phase 0 runs entirely on already-cached public `1000 Genomes Phase 3` `GRCh37` chromosomes `19–22` (`352.90 cM`, `5,601,094` biallelic SNPs, `698` valid `0.50 cM` blocks after structural and repeat masking; `0 GB` downloaded) under a pre-registered `GO`/`NO_GO` gate ([`DESIGN.md`](DESIGN.md), SHA-256 `ac995f717bbd...`) governing whether to download multi-GB ancient shotgun BAMs in Phase 1.

All `6/6` pre-registered calibration controls passed ([`outputs/controls.tsv`](outputs/controls.tsv)), and an independent determinism replay with a different worker count (`--workers 4`, `132.68 s` vs. primary `--workers 8`, `122.07 s`) reproduced all `9/9` output tables byte-for-byte ([`runtime.tsv`](runtime.tsv)).

| Control | Observed metric | Pre-registered criterion | Status |
|---|---|---|---|
| `CTRL_POS_SELF_THIN_0.25x` | `m >= 4` recall `18.4%` (`exp 18.0%`, `n=827`); `m >= 12` `52.7%` (`exp 60.2%`, `n=91`); `FPR 0.06%` | Within `8 pp` of analytical Poisson; `FPR <= 1%` | Pass |
| `CTRL_POS_SELF_THIN_0.5x` | `m >= 4` recall `41.2%` (`exp 39.4%`, `n=827`); `m >= 12` `83.5%` (`exp 88.2%`, `n=91`); `FPR 0.16%` | Within `8 pp` of analytical Poisson; `FPR <= 1%` | Pass |
| `CTRL_POS_LONG_TRACTS` | `R3_Bot_g10` modern `2.0 cM TV+TS` `AUPRC = 0.922`, recall `91.9%` vs. `1240K` `13.2%` (`0.5 cM TV`: `33.0%` vs. `0.3%`) | `2.0 cM TV+TS AUPRC >= 0.85`; `WGS > 1240K` | Pass |
| `CTRL_NEG_PERM` | Permuted `AUROC = 0.451`; permuted locus recall@5%FDR `0.006%` | `AUROC in [0.42, 0.58]`; recall `<= 2%` | Pass |
| `CTRL_NEG_SISTER_SPILLOVER` | `PEL` anchors (`EUR+AFR` outgroup) flag `50/50` (`100.0%`) `CHB` at `0.25×`; adding `EAS` drops `CHB` to `6/50` (`12.0%`; `0/50` `Shared2`) | Diagnostic logged | Pass |
| `CTRL_NEG_TRANSITION_DAMAGE` | `5%` cytosine deamination: `TV_only` `delta FPR = +0.00000` (`0.08% -> 0.08%`); `TV+TS` `6.6×` inflation (`0.34% -> 2.20%`) | `TV delta <= 0.5 pp`; `TS` inflation `>= 2×` | Pass |

Evaluated on the locked `0.50 cM` transversion-only (`TV_only`), `AF_bg <= 0.5%`, `0.25×` `err_0.5%` shotgun gate at `K = 8` anchors ([`outputs/decision.tsv`](outputs/decision.tsv)), Phase 0 returned **`VERDICT = NO_GO`** (`G1 = 0`, `G2 = 0`, `G3 = 1`):

| Gate | Locked criterion (`0.50 cM TV_only`, `0.25×`, `K = 8`, draw `0`) | Observed result | Outcome |
|---|---|---|---|
| **G1** (vs. `1240K` capture) | `>= 2/3` primary regimes beat `1240K_Block_Hard2` by `>= +20 pp` or `>= 3×` (with `>= 3%` floor and `95%` CI `> 0`) | `1/3` passed: `R3_Bot_g50` **`3.27%` vs `0.00%`** (`CI [+1.13, +4.04] pp`, pass); `R2_CLM_PUR` `1.79%` vs `0.002%` (`CI [+1.60, +1.93] pp`, below `3%` floor); `R1_FIN` `0.00%` vs `0.00%` (`R3_Diff_g50` `0.88%` vs `0.01%`) | **Fail (`0`)** |
| **G2** (vs. single rare TVs) | `WGS_Unphased_Hard2` beats `WGS_SingleRareTV` by `>= +15 pp` recall or `>= +0.15` AUPRC in `>= 2/3` noise modes (`err_0.5%`, `err_1.0%`, `batch_0.5%`) | `0/3` passed: recall gains ranged from `+0.26 pp` (`R3_Bot err_1.0%`) to `+3.57 pp` (`R3_Bot batch_0.5%`: `3.57%` vs `0.00%`, `CI [+2.06, +3.98] pp`), while single-site AUPRC remained higher (`-0.027` to `-0.084`) | **Fail (`0`)** |
| **G3** (no-phasing parity & person screening) | `Unphased/Phased` AUPRC ratio `>= 0.80` on `R2_CLM_PUR` and `R3_Bot_g50`, AND person `TPR@5%FPR >= 25%` on `R1_FIN` and `R2_CLM_PUR` | Ratios **`1.0056`** (`R2_CLM_PUR`) and **`1.0107`** (`R3_Bot_g50`); draw-0 person `TPR@5%FPR` **`37.5%`** (`15/40`, `R1_FIN`) and **`87.9%`** (`174/198`, `R2_CLM_PUR`) | **Pass (`1`)** |

Because `G1` and `G2` failed on the locked `0.50 cM` transversion-only gate, no multi-GB ancient BAM downloads were initiated.

### How the recall threshold affects the decision

The [design](DESIGN.md) allows an improvement of at least 20 percentage points or, below 10% baseline recall, at least threefold recall. Both alternatives require a positive lower confidence bound. For the relative test, [the implementation](run_phase0.py) uses `A ≥ 3 × max(B, 0.01)`, where `A` is whole-genome recall and `B` is capture recall. Thus even a very small baseline requires at least 3% recall.

Two [decision rows](outputs/decision.tsv) have positive baselines and change under the written threefold comparison. `R2_CLM_PUR` improves from 0.0022% to 1.7938%, and `R3_Diff_g50` from 0.0129% to 0.8786%. Both clear threefold and miss the implemented floor. The second is an additional scenario outside the three primary rows. For `R3_Bot_g50` (3.2710%) and `R1_FIN` (0%) the baseline is zero. A fold change is undefined there. The implemented 3% minimum admits the first and excludes the second. Any future use of the design needs an explicit zero-baseline rule.

The [recount](../verify_findings.py) preserves the original G1 decision and tests these alternatives separately. All six G2 comparisons with dense single transversions failed. The decision to stop before Phase 1 therefore holds even under a more permissive interpretation of G1.

## Why Narrow Transversion-Only Blocks Stall: The Molecular-Clock Density Ceiling

Full whole-genome sequencing removes the `1240K` ascertainment pinhole across the cohort as a whole, expanding the catalog of outgroup-rare (`AF_bg <= 0.5%`) transversions across `K = 16` anchors on `chr19–22` by **`126×–177×`** (`10,411` vs. `60` in `FIN`, `11,126` vs. `63` in `PEL`, `25,185` vs. `200` in `EAS`; [`outputs/density_census.tsv`](outputs/density_census.tsv)). Yet that cohort-wide gain does not populate an individual `0.50 cM` chromosome copy with dozens of linked rare transversions.

| Regime (`AF_bg <= 0.5%`) | `1240K` `0.5 cM TV` per hap | `WGS` `0.5 cM TV` per hap (`>=3`) | `WGS` `2.0 cM TV` per hap (`>=3`) | `WGS` `0.5 cM TV+TS` per hap (`>=3`) | `WGS` `2.0 cM TV+TS` per hap (`>=3`) |
|---|---:|---:|---:|---:|---:|
| `R1_FIN` (vs. `EUR`, `N=304`) | `0.004` | `0.59` (`5.0%`) | `2.32` (`28.5%`) | `2.00` (`22.7%`) | **`7.87` (`75.2%`)** |
| `R2_PEL` (vs. `EUR+AFR`, `N=387`) | `0.013` | `1.33` (`15.5%`) | `5.23` (`66.6%`) | `4.49` (`53.1%`) | **`17.69` (`95.3%`)** |
| `R3_EAS` (vs. `EUR+AFR`, `N=284`) | `0.032` | `2.15` (`25.2%`) | `8.49` (`83.4%`) | `7.28` (`68.2%`) | **`28.72` (`98.8%`)** |

The bottleneck is the human transversion mutation clock rather than array design. Inside a `0.50 cM` window (`~0.35–0.50 Mb`), a single chromosome carries on average only `0.59` (`FIN`), `1.33` (`PEL`), or `2.15` (`EAS`) outgroup-rare transversions; only `5.0%–25.2%` of individual haplotypes contain `>= 3` rare transversions at all. When a `0.25×` shotgun genome samples a heterozygous minor allele with probability `~11.75%` per site, observing `>= 2` minor reads inside one `0.50 cM` transversion-only block requires an unlikely Poisson tail event. Achieving `>= 40%` probability of `>= 2` minor reads at `0.25×` requires roughly `12` rare alleles per haplotype in the block—a threshold that `0.50 cM` transversions cannot reach, even with error-free sequencing.

## The Operating Phase Diagram: Where Dense WGS Anchors Break Through

Two levers cross that per-haplotype density floor without requiring `ancIBD`'s `>= 4–8 cM` length threshold: widening blocks from `0.50 cM` to `1.0–2.0 cM` and retaining transitions (`TV+TS`), which multiplies rare-variant density by `3.4×` ([`outputs/sensitivity.tsv`](outputs/sensitivity.tsv)). Retaining transitions is restricted to modern diploid WGS and `UDG = plus` ancient shotgun libraries; on `UDG = minus` libraries, `CTRL_NEG_TRANSITION_DAMAGE` shows `5%` cytosine deamination inflates `TV+TS` false positives `6.6×` (`0.34% -> 2.20%`) while leaving `TV_only` invariant (`+0.00000`).

| Regime & Setting (`K = 8`, `AF_bg <= 0.5%`, `<= 5%` locus FDR) | Depth / Noise | `1240K_Block` recall (`AUPRC`) | `WGS_Single` recall (`AUPRC`) | `WGS_Unphased_Hard2` recall (`AUPRC`) | `WGS_Shared2_Hard2` recall (`AUPRC`) |
|---|---|---:|---:|---:|---:|
| `R3_Bot_g50` `0.50 cM TV` | `0.25× err_0.5%` | `0.0%` (`0.093`) | `1.5%` (`0.171`) | `2.5%` (`0.121`) | `2.1%` (`0.116`) |
| `R3_Bot_g50` `2.00 cM TV` | `0.25× err_0.5%` | `0.1%` (`0.091`) | `3.8%` (`0.257`) | `14.0%` (`0.235`) | `6.8%` (`0.206`) |
| `R3_Bot_g50` `1.00 cM TV+TS`* | `0.25× err_0.5%` | `0.3%` (`0.096`) | `8.9%` (`0.322`) | **`19.6%` (`0.354`)** | `16.5%` (`0.307`) |
| `R3_Bot_g50` `2.00 cM TV+TS`* | `0.25× err_0.5%` | `0.8%` (`0.097`) | `12.2%` (`0.349`) | **`37.9%` (`0.539`)** | `31.1%` (`0.466`) |
| `R3_Bot_g50` `2.00 cM TV+TS`* | `0.50× err_0.5%` | `1.9%` (`0.106`) | `31.4%` (`0.479`) | **`53.3%` (`0.698`)** | `43.4%` (`0.606`) |
| `R3_Bot_g50` `1.00 cM TV+TS` | `modern clean` | `5.7%` (`0.140`) | `0.0%` (`0.836`) | **`88.6%` (`0.849`)** | `77.0%` (`0.748`) |
| `R3_Bot_g50` `2.00 cM TV+TS` | `modern clean` | `8.8%` (`0.178`) | `0.0%` (`0.788`) | **`90.0%` (`0.913`)** | `80.1%` (`0.855`) |
| `R2_CLM_PUR` `0.50 cM TV` | `0.25× err_0.5%` | `0.0%` (`0.234`) | `0.8%` (`0.295`) | `1.6%` (`0.246`) | `1.2%` (`0.243`) |
| `R2_CLM_PUR` `2.00 cM TV` | `0.25× err_0.5%` | `0.0%` (`0.226`) | `3.1%` (`0.413`) | `10.5%` (`0.303`) | `8.3%` (`0.288`) |
| `R2_CLM_PUR` `2.00 cM TV+TS`* | `0.25× err_0.5%` | `0.2%` (`0.228`) | `10.0%` (`0.527`) | `23.4%` (`0.512`) | **`32.9%` (`0.470`)** |
| `R2_CLM_PUR` `1.00 cM TV+TS` | `modern clean` | `1.2%` (`0.241`) | `0.0%` (`0.758`) | `55.6%` (`0.780`) | **`68.6%` (`0.739`)** |
| `R2_CLM_PUR` `2.00 cM TV+TS` | `modern clean` | `2.6%` (`0.245`) | `0.0%` (`0.705`) | `73.5%` (`0.880`) | **`85.2%` (`0.877`)** |

*\*`TV+TS` on ancient shotgun targets applies to `UDG = plus` (damage-repaired) libraries, not `UDG = minus`.*

Three operational behaviors stand out in this phase diagram:

1. **Multi-marker blocks invert the single-site tradeoff at strict locus FDR once density crosses `~10` sites/haplotype.** On `1.0–2.0 cM TV+TS` modern WGS, `WGS_SingleRareTV` collapses to **`0.0%` recall at `<= 5%` locus FDR** because any pure host chromosome scanning dozens of `AF_bg <= 0.5%` sites frequently carries one leaked low-frequency allele; requiring `>= 2` concordant anchor-matched variants inside the same anchor block (`Hard2`) rejects single-site leaks and lifts recall to **`73.5%–90.0%`** (`85.2%` for `WGS_Shared2_Hard2` on real admixed `CLM/PUR`). At `0.25×` `err_0.5%` (`2.0 cM TV+TS`), `Hard2` beats `WGS_SingleRareTV` by **`+22.9` to `+25.7 pp`** (`32.9%` vs. `10.0%` on `CLM/PUR`; `37.9%` vs. `12.2%` on `R3_Bot_g50`) and beats `1240K` by `> 30 pp`.
2. **Batch-artifact immunity holds even in narrow `0.50 cM` blocks.** Under correlated `batch_0.5%` error (`0.25×`, `R3_Bot_g50`, `0.50 cM TV`, mean of 2 draws; [`outputs/locus_benchmark.tsv`](outputs/locus_benchmark.tsv)), `WGS_SingleRareTV` drops from `15.4%` (`clean`) to `0.07%` (`batch_0.5%`), whereas `WGS_Unphased_Hard2` holds steady (`3.28%` `clean` vs. `3.39%` `batch_0.5%`).
3. **Relaxing the outgroup rarity threshold degrades strict locus FDR.** Raising `AF_bg` from `0.5%` to `1.0%` or `2.0%` on `0.50 cM TV` modern WGS slightly raises `AUPRC` (`0.361 -> 0.401` on `R3_Bot_g50`) yet drops `WGS_Unphased_Hard2` recall at `<= 5%` FDR from `31.7%` to `0.4%`, as pairs of `1%–2%` host alleles begin colliding within one block (`WGS_Shared2_Hard2` tolerates `1.0%` [`30.1%`] before collapsing at `2.0%` [`0.5%`]).

## Person-Level Screening, Phasing Parity, Sampling Ceilings, and Spillover

### Person-level classification at `0.25×` (`chr19–22` only)

Summing `0.50 cM TV_only` anchor evidence across just `chr19–22` (`~10%` of the autosome) already separates target individuals from controls at `0.25× err_0.5%` (`K = 8`, means across anchor draws; [`outputs/person_benchmark.tsv`](outputs/person_benchmark.tsv)):

| Regime / Target (`0.25× err_0.5%`, `chr19–22`, `0.50 cM TV`) | `1240K_Block` `AUC` (`TPR@5%`) | `1240K_CommonTV` `AUC` (`TPR@5%`) | `WGS_Unphased_Hard2` `AUC` (`TPR@5%`) | `WGS_Shared2_Hard2` `AUC` (`TPR@5%`) | `WGS_SingleRareTV` `AUC` (`TPR@5%`) |
|---|---:|---:|---:|---:|---:|
| `R1_FIN` (`40` vs `100 EUR`, `3` draws) | `0.504` (`0.8%`) | `0.957` (`86.7%`) | `0.858` (`50.8%`) | `0.643` (`32.5%`) | **`0.986` (`90.8%`)** |
| `R2_PEL` (`33` vs `104 EUR`, `2` draws) | `0.508` (`1.5%`) | `1.000` (`100.0%`) | `1.000` (`100.0%`) | `1.000` (`100.0%`) | `1.000` (`100.0%`) |
| `R2_CLM_PUR` (`198` vs `104 EUR`, `2` draws) | `0.505` (`1.0%`) | `0.787` (`55.3%`) | `0.953` (`87.1%`) | `0.924` (`85.4%`) | **`0.984` (`95.0%`)** |
| `R3_Bot_g50` (`60` vs `60 EUR`, `2` draws) | `0.500` (`0.8%`) | — | `0.986` (`95.8%`) | `0.978` (`92.5%`) | **`1.000` (`100.0%`)** |
| `R3_Diff_g50` (`60` vs `60 EUR`, `2` draws) | `0.508` (`1.7%`) | — | `0.914` (`73.3%`) | `0.899` (`69.2%`) | **`0.971` (`90.0%`)** |

Two practical boundaries follow from this table. First, on admixed genomes carrying `17%–29%` target ancestry (`CLM/PUR`), `WGS` rare variants substantially outperform global `1240K` common-SNP allele-frequency LLRs (`0.953–0.984` vs. `0.787` AUROC; `87.1%–95.0%` vs. `55.3%` TPR@5%FPR), whereas on homogeneous `FIN`, global `1240K` common transversions already reach `0.957` AUROC (`86.7%` TPR). Second, when aggregating whole-genome person scores under i.i.d. `0.5%` sequencing error, unclustered `WGS_SingleRareTV` achieves higher person-level `AUROC` and `TPR` than `0.50 cM` `WGS_Unphased_Hard2` across every regime. Block clustering therefore earns its advantage in **locus-level tract localization** (`1.0–2.0 cM TV+TS`) and **correlated batch-error rejection**, rather than whole-genome person screening in narrow transversion windows.

### Zero anchor-phasing requirement

Unphased diploid anchors (`WGS_Unphased_Hard2`) match or slightly exceed oracle phased single-chromosome anchors (`WGS_Phased_Hard2`) at both `0.25×` (`AUPRC` ratios `1.006` on `R2_CLM_PUR` and `1.011` on `R3_Bot_g50`) and modern diploid depth (`0.373` vs. `0.348` on `R2_CLM_PUR`; `0.354` vs. `0.279` on `R3_Bot_g50`). Scoring both diploid homologs per anchor avoids dropping a shared block when an anchor carries a recombination breakpoint inside the window, and it removes any dependence on donor-sensitive `GLIMPSE2` phasing of deep ancient anchors (cf. [Study 84](../84_diploid_phase_gate/README.md)).

### Founder-bottleneck vs. diffuse-population sampling ceiling

Anchor yield depends sharply on population structure ([`outputs/sampling_and_decomp.tsv`](outputs/sampling_and_decomp.tsv); [`outputs/locus_benchmark.tsv`](outputs/locus_benchmark.tsv)):

- **Real `R2_PEL` IBD capture grows smoothly with `K`.** Averaged across draws `0` and `1`, the share of painted Indigenous `0.50 cM` blocks in `MXL/CLM/PUR` overlapping `>= 0.5 cM` phased IBD with at least one `PEL` anchor rises from `18.5%` (`K=1`) to `30.5%` (`K=2`), `47.9%` (`K=4`), `62.2%` (`K=8`), and `76.0%` (`K=16`), while background overlap in `EUR` controls rises from `4.2%` to `25.3%`. Conditional recall is `~1.4×–2.3×` higher inside `>= 0.5 cM` anchor-IBD blocks (`26.2%` vs. `19.0%` outside at `K=16` modern clean; `2.3%` vs. `1.6%` at `0.25×`), indicating that shorter `< 0.5 cM` shared sub-haplotypes still contribute usable signal outside `>= 0.5 cM` anchor IBD.
- **Bottlenecked founders vs. diffuse donors (`R3`).** On `0.50 cM TV` modern WGS (`K = 8`), a bottlenecked founder pool (`N_f = 16` lineages, `R3_Bottlenecked_Founder`) maintains **`32.4%` (`g=10`), `31.5%` (`g=25`), `30.6%` (`g=50`), `30.7%` (`g=100`), and `27.5%` (`g=200`)** recall on surviving `>= 50%`-foreign `0.50 cM` blocks (note that the Regime 3 mosaic generator tests tract fragmentation over fixed founder haplotypes without post-admixture lineage extinction or new mutations). Across the diffuse `60`-donor panmictic East Asian pool (`R3_Diffuse_EAS`), `K = 8` `WGS_Unphased_Hard2` recall drops to `8.9%` (`g=10`, high draw variance: `16.7%` draw `0` vs. `1.1%` draw `1`) and **`0.5%` (`g=50`)**, with `WGS_Shared2_Hard2` recovering `4.8%` (`g=50`) by discarding private anchor alleles.

### Outgroup-defined lineage specificity (`PEL -> CHB` spillover)

Rare WGS anchors isolate only the variation that separates the anchor cohort from the populations explicitly placed in the outgroup ([`outputs/sister_spillover.tsv`](outputs/sister_spillover.tsv)). At `0.25×` `err_0.5%` (`K = 8`, draw `0`), `PEL` anchors filtered against `EUR+AFR` flag **`50/50` (`100.0%`, `7.56` block hits/genome)** of held-out `CHB` East Asians alongside `87.9%` of `CLM/PUR` (`49/50`, `98.0%` for `WGS_Shared2_Hard2`). Adding `EAS` (`CDX+JPT+KHV`) to the outgroup cuts `CHB` false positives to **`6/50` (`12.0%`, `0.28` hits/genome)** for `WGS_Unphased_Hard2` and **`0/50` (`0.0%`, `0.04` hits/genome)** for `WGS_Shared2_Hard2`, while lowering `CLM/PUR` TPR from `87.9%` to `56.6%` (`53.0%` for `Shared2`) as pre-Beringian shared variants are filtered out. Any real-world ancient-anchor application therefore requires outgroups that explicitly include closely related sister populations whenever clade-specific attribution is claimed.

## Study Design, Verification, and Reproducibility

- **Cohort separation (`outputs/cohort_qc.tsv`):** All `6` cross-split kinship guards across Regimes `1–3` stayed below `max IBS = 0.825` (`0.790–0.825`, well below the `0.85` duplicate/first-degree cutoff), showing no cross-split duplicates or close-kin leakage between anchors, outgroups, targets, and controls.
- **Software & verification:** Fast `htslib` C extraction ([`extract_wgs_chr.c`](extract_wgs_chr.c)), bit-parallel phased IBD scanning ([`ibd_scan.c`](ibd_scan.c)), scoring and HMM painting ([`wgs_core.py`](wgs_core.py)), unit tests (`6/6` passed in [`test_wgs_anchors.py`](test_wgs_anchors.py)), full runner ([`run_phase0.py`](run_phase0.py)), figure generator ([`figure.py`](figure.py)), and standalone offline verifier ([`verify.py`](verify.py)) passing `9/9` SHA-256 table checks, `6/6` control assertions, gate recomputation, physical invariants, and a zero-private-path audit.
- **Implications for any future Phase 1:** Any real ancient-DNA Phase 1 belongs in the high-yield corner of this phase diagram rather than narrow transversion-only untreated libraries: **`1.0–2.0 cM` `TV+TS` unphased (or `Shared2`) WGS anchors** drawn from deep `UDG = plus` (damage-repaired) ancient shotgun genomes of a **bottlenecked or genetically distinct historical cohort**, evaluated against **modern whole genomes** and **`>= 0.25×` `UDG = plus` ancient shotgun targets** with closely related sister populations explicitly represented in the outgroup.
