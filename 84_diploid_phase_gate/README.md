# Study 84. Diploid read depth saturates genotypes without unlocking donor-independent GLIMPSE2 phase

**Single-sample `GLIMPSE2` imputation from diploid reads fails the pre-registered Phase-A gate (`NO_GO`), ruling out a large two-period ancient BAM download for phased short-pair or local-haplotype scoring.** Increasing sequencing depth from single-allele calls to `2.0×–4.0×` drives diploid genotype accuracy to `97.8%–99.1%` in 200-generation simulations (`98.4%–99.9%` on `27,417` high-depth direct calls across `15` real ancient genomes). Yet short ancient reads carry no physical linkage across `0.06–0.44 cM` (`~60–440 kb`), so phase between heterozygotes remains governed by the modern reference panel: swapping European donors out of the reference panel still reverses `35.3%–36.9%` of doubly-heterozygous short-pair phase calls at `2.0×–4.0×` in simulations and `35.6%–38.2%` across the `15` real ancient genomes (failing Criterion 3's `75%` floor at every depth).

Decomposing the 768-network [Study 82](../82_linked_pattern_affinity/README.md) corridor transfer separates two distinct components inside linked-marker scores. **Inferred phase** (`changing` minus `phase_control`) adds `+6.9` to `+8.3` percentage points at `2.0×–4.0×` only when matched European donors remain in the panel, collapsing to `+1.8` (`[-2.5, +10.1]`) and `−0.5` (`[-3.5, +4.6]`) points when those donors are replaced. By contrast, **unphased within-person diploid dosage covariance** (`phase_control` minus `sites`) delivers `+6.3` to `+8.2` percentage points at `2.0×` and `+6.4` to `+7.4` points at `4.0×` under both donor panels, cuts donor-swap ranking reversals from `18–20` down to `0–4` out of `224`, and tracks true short-pair covariance more closely than phased calls whenever matched donors are absent.

[Pre-registered design](DESIGN.md) · [Summary tables](outputs/) · [Portable verifier](verify.py) · [Runtime ledger](runtime.tsv)

![Diploid genotypes saturate near 99% by 2x–4x while single-sample GLIMPSE2 short-pair phase plateaus below 65% under donor replacement, leaving unphased diploid covariance as the donor-robust component of Study 82's linked-marker gain.](figures/phase_gate.png)

## Gate verdict across depths

All criteria were locked in [DESIGN.md](DESIGN.md) before running imputation. Advancing to a two-period ancient BAM cohort required clearing all three criteria at a realistic ancient depth (`<= 2.0×`): **(C1)** `>= +5.0` percentage points corridor recovery over imputed single-SNP frequencies with paired 95% lower bound `> 0` and `<= 5%` whole-search error under both donor panels; **(C2)** centered short-pair $D_{st}$ correlation `r >= 0.50` and donor-shrinkage slope $\beta_{\text{signal}} >= 0.35$ under both panels; and **(C3)** real ancient `include`-vs.-`omit` doubly-heterozygous short-pair phase agreement `>= 75%` overall (`>= 70%` in prehistoric and non-European strata) within `10` points of Module 1.

| Depth | Min corridor gain (`C1`, `lo`) | `C1` | Min $D_{st}$ `r` / $\beta_{\text{signal}}$ (`C2`) | `C2` | M1 `inc` vs `omit` | M2 real ancient (`all` / `prehist` / `non-Eur`) | `C3` | Verdict |
|---|---:|:---:|---:|:---:|---:|---:|:---:|:---:|
| `0.5×` | `+4.9 pp` (`−2.3`) | `0` | `0.649` / `0.385` | `1` | `58.4%` | `57.7%` / `57.7%` / `57.2%` | `0` | `NO_GO` |
| `1.0×` | `+14.1 pp` (`+4.1`) | `1` | `0.726` / `0.506` | `1` | `60.3%` | `60.4%` / `60.2%` / `59.2%` | `0` | `NO_GO` |
| `2.0×` | `+10.0 pp` (`+4.4`) | `1` | `0.778` / `0.598` | `1` | `63.1%` | `61.8%` / `60.5%` / `60.8%` | `0` | `NO_GO` |
| `4.0×` (`M2: full`) | `+7.0 pp` (`+3.5`) | `1` | `0.806` / `0.655` | `1` | `64.7%` | `64.4%` / `63.4%` / `63.1%` | `0` | `DIAGNOSTIC_4X` |

[Decision ledger](outputs/decision.tsv) · [Module 1 panel stability](outputs/m1_panel_stability.tsv) · [Module 2 calibration](outputs/m2_calibration.tsv)

Two features of this table stand out. First, Module 1's simulated `include`-vs.-`omit` phase stability tracks Module 2's `15` real ancient genomes within `0.2–1.3` percentage points at every depth (`58.4%` vs. `58.0%` at `1-allele`, `60.3%` vs. `60.4%` at `1.0×`, `63.1%` vs. `61.8%` at `2.0×`, and `64.7%` vs. `64.4%` at `4.0×`/full). The `NO_GO` outcome does not depend on an unusual ancient-vs.-simulation gap; single-sample `GLIMPSE2` phasing fails Criterion 3 on both simulated and real genomes alike. Second, Criteria 1 and 2 pass at `1.0×` and `2.0×` because diploid genotypes themselves recover accurately (`95.0%–98.4%`), preserving unphased within-person allele covariance even where inferred phase fails.

## Module 1: Genotype accuracy, switch error, and donor-LD shrinkage

Simulating `128` 200-generation diploids (`4` provinces × `2` sister regions × `2` epochs separated by `100` turnover generations) on chromosomes `19–22` from [Study 81](../81_mesoscale_pattern_affinity/outputs/donors.tsv)'s `91` evaluation founders—strictly excluded from both `800`-donor `GLIMPSE2` reference panels—isolates imputation error from donor leakage (`78,586` polymorphic SNPs; `12,538` unmasked strand-unambiguous transversions; `144,416` common `0.06–0.44 cM` pairs).

| Depth & panel | `GP >= 0.99` | Geno acc. (`het` rec.) | Adj-het `SER` (`/ cM`) | Short-pair phase vs. truth (`0.06–0.44 cM`) | Fitted switch $\rho_{\text{sw}}$ (`/ cM`) | Centered $D_{st}$ `r` (phased / unphased) | Shrinkage $\beta_{\text{signal}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `1-allele` · `include` | `44.1%` | `92.7%` (`83.1%`) | `15.7%` (`1.00`) | `67.8%` | `1.67` | `0.769` / **`0.789`** | `0.524` |
| `1-allele` · `omit` | `37.8%` | `90.8%` (`80.3%`) | `19.0%` (`1.16`) | `59.9%` | `4.13` | `0.700` / **`0.760`** | `0.448` |
| `1.0×` · `include` | `59.8%` | `95.0%` (`89.6%`) | `14.4%` (`0.98`) | `70.0%` | `1.46` | `0.798` / **`0.813`** | `0.592` |
| `1.0×` · `omit` | `53.6%` | `93.4%` (`87.3%`) | `17.8%` (`1.19`) | `61.5%` | `3.58` | `0.726` / **`0.791`** | `0.506` |
| `2.0×` · `include` | `80.2%` | `97.8%` (`95.4%`) | `12.6%` (`0.92`) | `73.3%` | `1.12` | `0.844` / **`0.846`** | `0.686` |
| `2.0×` · `omit` | `75.7%` | `96.9%` (`94.1%`) | `16.3%` (`1.17`) | `63.8%` | `3.05` | `0.778` / **`0.835`** | `0.598` |
| `4.0×` · `include` | `92.1%` | `99.1%` (`98.3%`) | `11.5%` (`0.86`) | `75.3%` | `1.05` | **`0.869`** / `0.862` | `0.742` |
| `4.0×` · `omit` | `89.7%` | `98.8%` (`97.7%`) | `15.4%` (`1.14`) | `65.5%` | `2.67` | `0.806` / **`0.857`** | `0.655` |
| `2.0×` · `include` (`shuffle`) | `51.3%` | `69.3%` (`65.0%`) | `25.2%` (`1.25`) | `55.5%` | `5.78` | `0.167` / `0.005` | `0.123` |

[Genotypes](outputs/m1_genotype.tsv) · [Phase accuracy](outputs/m1_phase.tsv) · [Distance bins](outputs/m1_phase_bins.tsv) · [Covariance shrinkage](outputs/m1_dst_shrinkage.tsv)

Raising depth from `1-allele` to `4.0×` cuts genotype errors by nearly an order of magnitude (`7.3%` to `0.85%` under `include`; `9.2%` to `1.22%` under `omit`), whereas short-pair phase accuracy rises by only `7.5` points under `include` (`67.8%` to `75.3%`) and `5.6` points under `omit` (`59.9%` to `65.5%`). Across the `10` distance bins from `0.01` to `2.50 cM`, Markov switch rates remain high even at `4.0×` (`1.05 / cM` with European donors, `2.67 / cM` without them). As a result, adding `GLIMPSE2`'s inferred phase term (`h_s h_t / 4`) actually lowers correlation with true centered $D_{st}$ compared with unphased diploid covariance at every `omit` depth (`0.778` vs. `0.835` at `2.0×`; `0.806` vs. `0.857` at `4.0×`) and every `include` depth through `2.0×`.

On the `128`-person direct regional ranking ([m1_ranking.tsv](outputs/m1_ranking.tsv), [m1_reversals.tsv](outputs/m1_reversals.tsv)), `freq_common` already places `8 / 8` true partners first (`56 / 56` true-vs.-rival pairs) across all depths and matches `220 / 224` (`include`) and `218 / 224` (`omit`) pairwise orderings of the `true_phase` matrix at `2.0×` with only `4` donor reversals (`2` at `4.0×`). Scoring phased short pairs (`Dst_phase`) or marginal-subtracted `4`-SNP local haplotypes (`hap4_resid`) neither improves ordering agreement (`175–182 / 224` alone, `201–212 / 224` combined with `freq_common`) nor resists donor swaps (`20` and `26` reversals at `2.0×`; `18` and `22` at `4.0×`), whereas `Dst_unphased` holds reversals down to `4 / 224` at `2.0×` and `0 / 224` at `4.0×`. Shuffling read counts within communities (`shuffle`) collapses `r_unphased` to `0.002–0.030` while leaving a residual `r_centered = 0.099–0.194` driven purely by reference-panel LD applied to the preserved community frequencies.

## Module 2: Real ancient pileup calibration (`15` independent genomes)

All `15` retained independent genomes with chr19–22 depth `>= 2.0×` in [Study 83's archive audit](../83_imputed_regional_affinity/outputs/archive.tsv) (`KK1` `10.19×`, `RISE497` `8.13×`, `I1565` `6.12×`, `I23448` `5.79×`, `syr013` `5.75×`, `AKB001` `4.84×`, `I20705` `3.92×`, `gun011` `3.77×`, `I20549` `3.62×`, `CGG_2_018927` `3.42×`, `I11095` `3.27×`, `CGG_2_106718` `3.04×`, `I20309` `2.94×`, `OST002` `2.31×`, `CGG_2_106749` `2.02×`) were nested-thinned to `2.0×`, `1.0×`, `0.5×`, and `1-allele` and imputed under Study 83's `include` and `omit` panels.

| Stratum (`n`) | Depth | `GP >= 0.99` (`inc` / `omit`) | Direct `DP >= 8` acc. (`het` rec.) | `inc` vs. `omit` short-pair phase | vs. `full_inc` (`5` genomes `>= 5×`) |
|---|---|---:|---:|---:|---:|
| All (`15`) | `1-allele` | `34.4%` / `30.8%` | `91.5%` (`79.3%`) | `58.0%` | `60.1%` |
| All (`15`) | `1.0×` | `52.7%` / `49.2%` | `95.7%` (`90.8%`) | `60.4%` | `61.7%` |
| All (`15`) | `2.0×` | `73.8%` / `70.9%` | `98.4%` (`96.6%`) | `61.8%` | `62.4%` |
| All (`15`) | `full` (`2–10×`) | `86.6%` / `84.7%` | `99.9%` (`100.0%`) | `64.4%` | `100.0%` (`omit`: `64.0%`) |
| Late Europe (`3`) | `2.0×` / `full` | `80.9%` / `87.3%` | `99.8%` (`100.0%`) | `65.6%` / `68.8%` | — |
| Prehistoric WE (`3`) | `2.0×` / `full` | `75.8%` / `89.5%` | `98.1%` (`95.9%`) | `60.5%` / `63.4%` | `65.0%` / `100.0%` (`omit`: `65.4%`) |
| Non-Eur / Steppe (`9`) | `2.0×` / `full` | `70.8%` / `85.5%` | `98.5%` (`96.9%`) | `60.8%` / `63.1%` | `60.8%` / `100.0%` (`omit`: `63.1%`) |

[Sample manifest](outputs/m2_samples.tsv) · [Stratum calibration](outputs/m2_calibration.tsv) · [Per-sample table](outputs/m2_per_sample.tsv)

Even at full depth—where `KK1` (`10.19×`), `RISE497` (`8.13×`), `I1565` (`6.12×`), `I23448` (`5.79×`), and `syr013` (`5.75×`) reach `99.6%–99.9%` diploid concordance and `100.0%` heterozygote recall against `DP >= 8` direct calls—replacing the `312` European donors still flips `29.9%` of short-pair phase calls in `KK1`, `32.2%` in `RISE497`, `38.3%` in `syr013`, `40.0%` in `I1565`, and `40.5%` in `I23448`. Late European genomes (`CGG_2_106718`, `CGG_2_106749`, `CGG_2_018927`) remain higher than prehistoric or non-European genomes (`65.6%` vs. `60.5%–60.8%` at `2.0×`), yet every stratum falls short of the `75%` Criterion 3 threshold.

## Study 82 corridor transfer: Separating unphased diploid covariance from inferred phase

Applying each `(depth, panel)` genotype confusion matrix, continuous-time Markov switch process, and calibrated residual donor-shrinkage operator (`Track B: geno_switch_shrink`, preventing double-counting of switch-induced attenuation) to Study 82's `1,920` fresh 200-generation networks (`384` fit, `768` calibration, `768` evaluation = `1,536` true turnover corridors, `<= 5%` whole-search false-corridor rate) yields the decomposition below:

| View (`Track B`) | `sites` | `phase_control` (unphased diploid) | `changing` (phased) | Unphased gain (`phctl − sites`, 95% CI) | Phase-only gain (`chg − phctl`, 95% CI) | Total gain (`chg − sites`, 95% CI) | Error seeds |
|---|---:|---:|---:|---:|---:|---:|---:|
| `true_phase` (control) | `72.7%` | `80.1%` | `89.8%` | `+7.4` `[+1.4, +10.4]` | `+9.8` `[+7.1, +14.6]` | `+17.2` `[+10.9, +21.5]` | `2.3%` |
| `1-allele` · `include` | `56.4%` | `61.0%` | `68.2%` | `+4.6` `[−1.8, +15.3]` | `+7.2` `[+1.1, +14.1]` | `+11.8` `[+5.9, +24.7]` | `2.0%` |
| `1-allele` · `omit` | `45.9%` | `54.2%` | `56.9%` | `+8.3` `[+2.1, +12.2]` | `+2.7` `[−6.7, +8.1]` | `+11.0` `[+0.5, +15.8]` | `1.4%` |
| `1.0×` · `include` | `61.5%` | `70.6%` | `77.7%` | `+9.1` `[+0.9, +17.5]` | `+7.1` `[+1.6, +13.2]` | `+16.2` `[+6.3, +26.4]` | `2.3%` |
| `1.0×` · `omit` | `56.2%` | `60.4%` | `70.3%` | `+4.2` `[−0.1, +14.1]` | `+10.0` `[−0.8, +15.3]` | `+14.1` `[+4.1, +24.0]` | `2.6%` |
| `2.0×` · `include` | `69.5%` | `75.8%` | `84.2%` | `+6.3` `[+2.0, +10.9]` | `+8.3` `[+2.4, +13.3]` | `+14.6` `[+9.0, +19.9]` | `2.9%` |
| `2.0×` · `omit` | `66.5%` | `74.7%` | `76.5%` | **`+8.2`** `[+1.9, +14.6]` | **`+1.8`** `[−2.5, +10.1]` | `+10.0` `[+4.4, +18.2]` | `2.0%` |
| `4.0×` · `include` | `71.4%` | `77.8%` | `84.7%` | `+6.4` `[+1.1, +10.7]` | `+6.9` `[+2.6, +9.8]` | `+13.3` `[+6.7, +17.3]` | `2.7%` |
| `4.0×` · `omit` | `71.5%` | `79.0%` | `78.5%` | **`+7.4`** `[+4.2, +10.6]` | **`−0.5`** `[−3.5, +4.6]` | `+7.0` `[+3.5, +12.5]` | `2.6%` |

[Transfer performance](outputs/transfer_performance.tsv) · [Contrasts](outputs/transfer_contrasts.tsv) · [Unphased decomposition](outputs/transfer_unphased_decomp.tsv) · [Error limits](outputs/transfer_limits.tsv)

The `true_phase` positive control reproduces Study 82's `+17.2` percentage point gain (`[+10.9, +21.5]`) to the decimal. Under real-`GLIMPSE2` error profiles at `2.0×` and `4.0×`, Track A (`geno_switch`) and Track B (`geno_switch_shrink`) agree within `1.2` points across all views, showing that switch error—rather than extra post-switch shrinkage—drives the phase drop. Crucially, the secondary `phase_control` decomposition exposes why Criteria 1 and 2 passed even while phase stability failed: **unphased diploid genotypes alone (`phase_control`) retain `+6.3` to `+8.2` percentage points over single-SNP frequencies at `2.0×–4.0×` regardless of whether European donors are present**, whereas the incremental gain from `GLIMPSE2`'s inferred phase (`changing − phase_control`) vanishes once matched European donors are removed (`+1.8` and `−0.5` points, both intervals crossing zero).

## Scope limits and consequences for next steps

- **Do not assemble a large ancient BAM cohort for single-sample `GLIMPSE2` phased pair scoring.** Because ancient fragments rarely span tens of kilobases, deeper short-read sequencing saturates diploid genotypes without making single-sample `GLIMPSE2` phase donor-independent. Recovering donor-robust short-range phase in ancient cohorts would require cohort/pedigree/IBD phasing rather than deeper single-sample imputation against modern panels.
- **Unphased diploid dosage covariance is an exploratory lead, not yet validated on a real two-period cohort.** The `+6.3` to `+8.2` percentage point `phase_control − sites` gain comes from Study 82's 200-generation simulation transfer (`2,801` sites across `22` autosomes); whether `>= 2×` real ancient diploid cohorts show a matching improvement on real regional comparisons remains untested.
- **Next zero-download tests remain open.** Testing whether multilocus patterns add independent population-marker value on existing pseudohaploid ancient cohorts shifts cleanly to non-marginal-frequency tasks and representation audits that need no BAM downloads (combinatorial low-marginal-`Δp` scans, [HYPERGRAPH_DESIGN.md](../../genetic-pattern-atlas/audits/HYPERGRAPH_DESIGN.md), admixture-timing / cross-site IBD prediction, `n = 1` outlier-to-source discovery under error/damage, and deep-time `H0` / non-European ancient patterns vs. modern imputation).

## Verification and reproducibility

All `6` unit tests (`test_gate.py`) passed before execution. Primary runs (`14` workers on `geekom`, `nice -n 15`, `7,256` `GLIMPSE2` runs in `1,015.1 s`, `2.3 GB` total disk; `1,920`-network Study 82 transfer in `266.0 s`) were replayed at `8` workers on chr22 (`1,814` `GLIMPSE2` runs, `337.7 s`) and across the full Study 82 transfer (`448.9 s`), producing byte-identical outputs across all `8` chr22 tables/JSON and all `6` transfer tables (`cmp` exit `0`). Run the standalone verifier offline with:

```sh
python3 -BS 84_diploid_phase_gate/verify.py
```

Full computational replay instructions live in [reproduce.sh](reproduce.sh) and [outputs/inputs.tsv](outputs/inputs.tsv). This study adds no kinship links and leaves the public registry unchanged.
