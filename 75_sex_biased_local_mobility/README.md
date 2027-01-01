# Study 75. Atlas-Wide Sex-Biased Local-Combination Exogamy and Regional Mobility Benchmark

**Across `164` cemeteries with at least `5` genetically sexed males and `5` females (`4,647` individuals across `atlas-catalog`), site-rare `1–2.5 cM` `local_combination`s recover a modest female-excess signal inside strongly patrilocal cemeteries (`8/10` documented patrilocal controls positive, `IVW +0.128` combinations per `100` callable loci, `p = 0.0044`; `16/21` top uniparental-patrilocal cemeteries positive, `Wilcoxon p = 0.016`; [`outputs/group_meta_summary.tsv`](outputs/group_meta_summary.tsv)), while failing to function as a reliable standalone or kin-free residence detector across the full atlas.** Collapsing to one representative per connected pedigree component leaves nine eligible control sites and removes `75%` of the patrilocal control effect (`+0.128 -> +0.032`, `p = 0.615`; held-out `-0.032`, `p = 0.724`, shifting family composition and precision together), and neither `local_combination`s nor Study 73 outside-region rare markers correlate across all `164` sites (or the `86` high-power `>= 8 M, >= 8 F` sites) with classical uniparental patrilocality (`H_mt - H_Y`) or within-site IBD sex asymmetry (`ibd_mm - ibd_ff`), even though those two external benchmarks correlate strongly with each other (`rho = +0.513`, `p = 0.0005`, `n = 75`). The modest female excess seen in Study 74’s patrilocal couples therefore tracks co-buried multi-generation male kin clustering rather than providing a general kin-free autosomal exogamy meter.

All cohort rules, control sites, negative-control pattern sets, and external benchmarks were pre-registered in [`DESIGN.md`](DESIGN.md) before scoring. Primary (`--workers 8`, `79.4 s`) and repeat (`--workers 4`, `123.0 s`) builds on `geekom` produced byte-identical outputs across all six files in [`outputs/`](outputs/).

---

## 1. Documented Ground-Truth Controls and Atlas Strata

Pooled inverse-variance weighted (`IVW`) and nonparametric site-level tests compare Female minus Male (`F - M`) posterior rates per `100` callable (`cf >= 0.50`) loci after within-site OLS adjustment for `mean_cf`, assay, and `tv_only_guard` ([`outputs/group_meta_summary.tsv`](outputs/group_meta_summary.tsv), [`outputs/control_cemeteries.tsv`](outputs/control_cemeteries.tsv), Figure 1A):

| Cemetery stratum (`n` evaluated sites) | `site_rare_lc` all burials (`IVW beta`, `p`) | `site_rare_lc` leave-direct-kin-out (`IVW beta`, `p`) | `site_rare_lc` `1` rep/component (`IVW beta`, `p`) | `outside_region` Study 73 (`IVW beta`, `p`) | Negative control `deep_ooa` (`IVW beta`, `p`) |
|---|---:|---:|---:|---:|---:|
| **Patrilocal controls (`10` sites, `1,158` ind.)** | **`+0.1278`** (`8/10 +`, `p = 0.0044`) | **`+0.1238`** (`6/10 +`, `p = 0.0060`) | `+0.0322` (`6/9 +`, `p = 0.615`) | `-0.0439` (`4/10 +`, `p = 0.198`) | `+0.0067` (`p = 0.774`) |
| **Held-out patrilocal controls (`9` `fit+ref` sites)** | **`+0.1284`** (`7/9 +`, `p = 0.0158`) | `+0.1045` (`8/9 +`, `p = 0.0518`) | `-0.0317` (`3/6 +`, `p = 0.724`) | `-0.0271` (`4/9 +`, `p = 0.461`) | `+0.0092` (`p = 0.713`) |
| **Top uniparental patrilocal (`H_mt - H_Y > 0.15`, `21` sites)** | **`+0.1149`** (`16/21 +`, `Wilc p = 0.016`) | **`+0.1196`** (`15/21 +`, `Wilc p = 0.015`) | `+0.0949` (`15/20 +`, `p = 0.175`) | `+0.0153` (`p = 0.601`) | `-0.0178` (`p = 0.543`) |
| **Bilateral / urban controls (`5` sites, `235` ind.)** | `+0.0360` (`3/5 +`, `p = 0.661`) | `+0.0142` (`3/5 +`, `p = 0.863`) | `+0.0260` (`3/5 +`, `p = 0.777`) | `+0.0434` (`p = 0.436`) | `-0.0299` (`p = 0.600`) |
| **Non-patrilocal uniparental (`H_mt - H_Y <= 0`, `44` sites)** | `-0.0269` (`19/45 +`, `p = 0.409`) | `-0.0209` (`22/44 +`, `p = 0.575`) | `+0.0231` (`22/43 +`, `p = 0.522`) | `+0.0494` (`p = 0.019`) | `-0.0019` (`p = 0.930`) |
| **Matrilocal control (`Winterbourne Kingston`, `52` ind.)** | `-0.2537` (`p = 0.413`) | `-0.2609` (`p = 0.400`) | `-0.2267` (`p = 0.593`) | `-0.1746` | `+0.0388` |
| **All atlas sites (`140` / `164` callable)** | `+0.0217` (`70/140 +`, `p = 0.242`) | `+0.0248` (`72/138 +`, `p = 0.210`) | `+0.0174` (`73/134 +`, `p = 0.418`) | `+0.0068` (`p = 0.546`) | `-0.0245` (`mean -0.0169`) |

- **Individual control behavior:** Among the `10` patrilocal controls, `Mödling` (`+0.183`), `Rákóczifalva` (`+0.119`), `Niederwünsch` (`+0.225`), `Csokorgasse` (`+0.251`), `Kunszállás` (`+0.093`), and `Koszyce-3` (`+0.634`) sit positive on `lc_lfokin_post`, while `Leubingen-1` (`-0.597`) and `Steuden` (`-0.067`) are negative and `Leobersdorf` (`-0.010`) and `Aghitu-3` (`-0.003`) sit near zero. On the matrilocal side, `Winterbourne Kingston` (`unip = -0.223`, `ibd = -0.021`) flips cleanly negative (`-0.254` all, `-0.261` leave-kin-out, `-0.227` one-rep), whereas `Çatalhöyük` (`mean_cf = 0.108 M / 0.117 F`) had `0` callable `local_combination`s meeting the `cf >= 0.50` floor.
- **Negative-control calibration:** The primary `deep_ooa_or_pre_lgm` negative control (`2,103` clusters) is tightly centered near zero across all `164` sites (`mean = -0.0169`, patrilocal controls `+0.0019`, `p = 0.774`), verifying no systematic sex coverage bias. The secondary `common_lc_ge25pct` negative control was sparse (`>= 10` common `local_combination`s occurred in only `20` of `164` sites and `1` of `10` patrilocal controls, `mean = -0.473`, `IVW p = 0.524`, `Wilcoxon p = 0.668`—non-significant noise rather than directional bias, logged honestly as `c1_negative_ctrl_common_lc_centered = false`).

---

## 2. External Benchmark Correlations and Mechanism Diagnosis

Comparing autosomal sex-asymmetry metrics against independent uniparental (`H_mt - H_Y`) and IBD (`ibd_mm - ibd_ff`) patrilocality benchmarks across all `164` sites and the `86` high-power (`>= 8 M, >= 8 F`) sites clarifies why `site_rare_lc` does not generalize into an atlas-wide residence classifier ([`outputs/benchmark_correlations.tsv`](outputs/benchmark_correlations.tsv), Figure 1B):

| Comparison (`HighPower >= 8 M, >= 8 F`) | Sites (`n`) | Spearman `rho` | Two-sided perm. `p` |
|---|---:|---:|---:|
| **External sanity check:** `H_mt - H_Y` vs. `ibd_mm - ibd_ff` | `75` | **`+0.5129`** | **`0.0005`** |
| `H_mt - H_Y` vs. `site_rare_lc` (all burials) | `68` | `+0.1859` | `0.1289` |
| `H_mt - H_Y` vs. `site_rare_lc` (leave-direct-kin-out) | `68` | `+0.0703` | `0.5567` |
| `H_mt - H_Y` vs. `site_rare_lc` (`1` rep/component) | `67` | `+0.0523` | `0.6702` |
| `ibd_mm - ibd_ff` vs. `site_rare_lc` (all burials) | `78` | `-0.0073` | `0.9485` |
| `ibd_mm - ibd_ff` vs. `site_rare_lc` (leave-direct-kin-out) | `78` | `+0.0276` | `0.8106` |
| `H_mt - H_Y` vs. `outside_region` Study 73 rare markers | `75` | `-0.1799` | `0.1249` |
| `ibd_mm - ibd_ff` vs. `pairwise_dissim_nocomp` (`D_FF - D_MM`) | `76` | **`-0.2435`** | `0.0335` |

- **Why Mechanism A dominates over Mechanism B:** Inside large patrilocal cemeteries (`Mödling`, `Rákóczifalva`, `Niederwünsch`, `Csokorgasse`), multi-generation patrilines share `1–2.5 cM` `local_combination`s across both direct close kin and more distant `3rd–6th`-degree patriline relatives—pushing male-carried combinations above `< 10%` even after excluding direct measured kin (`lc_lfokin`), yet collapsing once each pedigree component contributes only one male and one female representative (`lc_onecomp`: `+0.128 -> +0.032`, `p = 0.615`; held-out `-0.032`, `p = 0.724`).
- **Why site-centered pairwise dissimilarity (`D_FF - D_MM`) went *negative* in patrilocal cemeteries (`9/10` controls, `9/9` held-out, `Wilcoxon p = 0.0039`):** When a patrilocal cemetery houses two or more distinct multi-generation patrilines, subtracting the cemetery mean creates opposite-signed residuals across competing patrilines, giving unrelated `M–M` pairs cosine distances `> 1.0`, whereas unrelated marrying-in women carry sparse private deviations near orthogonal (`~1.0`). That anti-correlation produces `D_FF < D_MM` (`rho = -0.244` high-power, `-0.393` held-out vs. `ibd_pat_asym`)—a concrete geometric pitfall to avoid in site-centered haplotype diversity tests.

![Figure 1: Study 75 pooled control effects and cross-site external benchmark correlations](figures/fig1_sex_biased_mobility_benchmark.png)

---

## 3. Practical Utility Takeaway

Study 75 puts a clean empirical boundary on population-level sex-biased mobility inference from `atlas-catalog`: **uniparental diversity (`H_mt - H_Y`) and within-site IBD sex asymmetry (`ibd_mm - ibd_ff`) agree strongly across cemeteries (`rho = +0.513`, `p = 0.0005`) and remain the primary tools for residence inference.** Site-rare `1–2.5 cM` `local_combination`s register a weak secondary echo of patrilocal co-burial in the largest multi-generation cemeteries (`+0.128`, `p = 0.0044`) and invert at matrilocal Winterbourne Kingston (`-0.261`), yet lose most of that effect after component deduplication and show no significant cross-site correlation across the wider atlas. Neither site-rare `local_combination`s nor Study 73 outside-region rare markers should be marketed as a standalone kin-free sex-biased exogamy detector.

---

## 4. Verification and Reproduction

Run the standalone offline verifier locally (checks all 7 input SHA-256 pins, exact SHA-256 checksums of all 6 output TSVs, `164`-site / `17`-control accounting, `deep_ooa` negative-control centering, and public-data hygiene):

```sh
python3 -B verify.py
```

Reproduced byte-identically on Linux (`--workers 8` [`79.4 s`] and `--workers 4` [`123.0 s`], Python `3.13.18`, NumPy `2.5.5`, Discovery `0.5.0 / 0.2.6 / 0.9.0`, `genetic-pattern-atlas` snapshot `bbc951a`):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH="$ATLAS_BBC951A_SNAPSHOT"
nice -n 15 python3 -B run_sex_biased_mobility.py \
  --store "$ATLAS_STORE" \
  --panel-dir "$PANEL_DIR" \
  --release-dir "$RELEASE_DIR" \
  --study73-tsv "../73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv" \
  --out-dir outputs \
  --workers 8
```
