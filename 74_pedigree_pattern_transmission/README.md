# Study 74. Pedigree Transmission, Multi-Chromosome Dissolution, and Sex-Biased Entry of Autosomal Patterns and Biographies

**Across `621` directed ancient parent–child pairs, `146` nuclear trios (`140` sex-resolved mother–father trios across `86` couples), `445` full-sibling pairs, `153` three-generation chains, and `38` four-generation chains—`100%` strictly held out from `atlas-catalog` pattern discovery (`619` `fit`, `2` `reference`, `0` `catalog`)—autosomal rare clusters and local combinations follow exact pseudohaploid Mendelian inheritance, while multi-chromosome pattern biographies dissolve rapidly across generations unless both parents carry multiple components.** In `m_obs = 2` to `4` rare clusters, single-parent trio transmission (`T_1`) and apparent carrier-parent dropout closely track the closed-form pseudohaploid sampling law (`T_1 = 0.5[1 - (1 + m)2^{-m}]`, dropout `2^{-m}`), whereas in larger `m >= 5` clusters observed transmission plateaus near `0.27–0.33` because individual carriers typically hold only a `3–4`-marker sub-haplotype of the full connected cluster. Across the `28` empirical multi-chromosome biographies wired into the cumulative history graph (`f7734405`), `9` definitions (`8` global plus Carpathian `hpat_685c92bd9ef3`) have active parent carriers at `>= 2` chromosomes in the pedigree cohort; across those `9`, parent–child chromosome retention averages `31.9%` (`506/1,587`), full siblings from the same two parents disagree on the `>= 2`-chromosome threshold `63.2%` of the time (`525/831`), and child `>= 2`-chromosome retention falls threefold from `80.8%` (`21/26`) when both parents meet the threshold to `26.7%` (`24/90`) when one meets it and the other carries zero components—reflecting what the parents carried while leaving marriage origins to separate evidence. Independent-couple sex-bias tests find no uniform paternal or maternal excess on Carpathian Avar biographies or outside-Europe rare markers, alongside an exploratory maternal excess in site-rare (`< 10%`) `local_combination`s inside patrilocal cemeteries (`5.17` vs `4.14`, unadjusted `Wilcoxon p = 0.026` on `29` call-fraction-matched couples). Use [outputs/pedigree_inventory.tsv](outputs/pedigree_inventory.tsv) for cemetery breakdowns, and consult the [family chronology](../71_west_eurasian_ancient_roots/calendar_review/RESULTS.md#late-period-sample-and-family-eligibility) before interpreting generations at Qulongsazha.

All cohort rules, SHA-256 input pins, positive controls, and negative-evidence criteria were pre-registered in [`DESIGN.md`](DESIGN.md) before scoring, with two informative discrepancies against naive diploid and one-meiosis expectations documented transparently in [`DESIGN.md` Section 7](DESIGN.md#7-post-initial-run-diagnostic-addendum). Primary (`--workers 8`, `90.5 s`) and repeat (`--workers 4`, `135.5 s`) builds against the locked `genetic-pattern-atlas` snapshot (`bbc951a`) produced byte-identical outputs across all nine files in [`outputs/`](outputs/).

---

## 1. Held-Out Pedigree Cohort and Discovery Isolation

Extracting verified `kind == "arm"` records from `genetic-networks` release `5b5f6c49` and intersecting with the `13,152` individuals in frozen `atlas-catalog` (`91f503e7`) yields a cycle-free directed pedigree graph (`0` cycles, `0` children with `> 2` parents, `0` same-sex two-parent conflicts; full panel and site counts in [`outputs/pedigree_inventory.tsv`](outputs/pedigree_inventory.tsv)):

- **Zero discovery leakage:** `619` of `621` directed parent–child pairs (`99.7%`) and `441` of `445` full-sibling pairs (`99.1%`) sit in the `fit` split; the remaining `2` parent–child and `4` full-sibling pairs sit in `reference`, leaving `0` pairs in `catalog` (`8,273` discovery individuals).
- **Pedigree depth and concentration:** `carpathian_migration` supplies `346` directed parent–child pairs (`163` at Rákóczifalva, `101` at Mödling, `36` at Kunszállás-Fülöpjakab, `32` at Leobersdorf) and `94` mother–father trios across `57` couples, followed by `slavic_period` (`72` PC, `18` trios; `60` PC at Niederwünsch), `central_europe_steppe_ba` (`52` PC, `10` trios), `central_europe_neolithic_ca` (`22` PC), `jewish` (`16` PC), `iron_age_nw_europe` (`13` PC), `east_asia_tibet_sw` (`12` PC), `east_asia_plains_ne_jp_kr` (`9` PC), `pontic_volga_steppe_ba` (`9` PC), and `siberia_far_east` (`8` PC). Across those same sites, `18,503` unrelated same-site pairs form the local background control.

---

## 2. Module 1 — Physical Mendelian Transmission and Pseudohaploid Physics

Across all `146` nuclear trios (`cf >= 0.50` in the child), every pattern tier satisfies strict Mendelian ordering `T_0 < U_site < UNREL_site_cond < T_1 < T_2`, symmetric parental transmission (`|T_1_pat - T_1_mat| <= 0.022`), and zero `UDG = minus` false-positive inflation ([`outputs/module1_mendelian_transmission.tsv`](outputs/module1_mendelian_transmission.tsv)):

| Pattern tier (`n` patterns) | `T_0` (`0` carrier parents) | `U_site` (site baseline) | `UNREL_cond` (same-site) | `T_1` (`1` carrier parent, `95%` CI) | `T_1_pat` vs `T_1_mat` | `T_2` (`2` carrier parents) | `PC` cond. (`621` pairs) |
|---|---:|---:|---:|---:|---:|---:|---:|
| All rare clusters (`3,204`) | `0.00245` (`452/184,138`) | `0.00835` | `0.0655` | `0.2007` (`608/3,030`; `0.186–0.215`) | `0.211` vs `0.189` | `0.6591` (`29/44`) | `0.2208` (`1,873/8,482`) |
| Rare `m = 2` (`2,064`) | `0.00219` (`293/133,768`) | `0.00567` | `0.0494` | `0.1554` (`217/1,396`; `0.143–0.180`) | `0.153` vs `0.150` | `0.6250` (`5/8`) | `0.1619` (`627/3,872`) |
| Rare `m >= 3` (`1,140`) | `0.00316` (`159/50,370`) | `0.01429` | `0.0797` | `0.2393` (`391/1,634`; `0.208–0.261`) | `0.260` vs `0.222` | `0.6667` (`24/36`) | `0.2703` (`1,246/4,610`) |
| Study 73 regional (`452`) | `0.00213` (`58/27,200`) | `0.00634` | `0.0889` | `0.2123` (`69/325`; `0.166–0.251`) | `0.231` vs `0.194` | `0.6667` (`4/6`) | `0.2072` (`190/917`) |
| Study 73 Tier-1 (`123`) | `0.00313` (`19/6,064`) | `0.01125` | `0.1173` | `0.2941` (`35/119`; `0.143–0.376`) | `0.359` vs `0.231` | `0.6000` (`3/5`) | `0.2754` (`103/374`) |
| `local_combination` (`919`) | `0.00172` (`67/38,871`) | `0.00903` | `0.1324` | `0.1031` (`64/621`; `0.083–0.114`) | `0.116` vs `0.094` | `0.7111` (`32/45`) | `0.2118` (`558/2,634`) |
| Biography `short_ld` (`5`) | `0.00000` (`0/101`) | `0.10289` | `0.4557` | `0.2759` (`8/29`; `0.000–0.400`) | `0.235` vs `0.333` | `1.0000` (`8/8`) | `0.5333` (`112/210`) |

**Why `T_1` sits below diploid `0.50` — empirical calibration of pseudohaploid random-read sampling (`module1b_pseudohaploid_curve.tsv`):** Our initial pre-registered diploid interval (`0.40 <= T_1 <= 0.65`) failed (`0.2123` on `study73_regional`) because random single-read sampling draws the transmitted chromosome with probability `0.5` at each site. For an intact `m`-marker haplotype inherited in single copy, a heterozygous child shows `>= 2` minor calls with probability `0.5[1 - (1 + m)2^{-m}]`, while a heterozygous carrier parent drops to `0` observed minor calls (appearing as a confident non-carrier) with probability `2^{-m}`. Stratifying by observed marker count `m_obs` separates two regimes (Figure 1A):

| Observed markers (`m_obs`) | Observed `T_1` (`>= 2` minor) | Analytical `0.5[1-(1+m)2^{-m}]` | Observed `both parents NC \| child carrier` | Analytical parent dropout `2^{-m}` |
|---|---:|---:|---:|---:|
| `m_obs = 2` | **`0.1397`** (`137/981`) | **`0.1250`** | **`0.2547`** (`n = 369`) | **`0.2500`** |
| `m_obs = 3` | `0.1971` (`108/548`) | `0.2500` | `0.1611` (`n = 180`) | `0.1250` |
| `m_obs = 4` | `0.3048` (`107/351`) | `0.3438` | `0.0989` (`n = 91`) | `0.0625` |
| `m_obs = 5` | `0.2722` (`46/169`) | `0.4062` | `0.2258` (`n = 31`) | `0.0312` |
| `m_obs = 6–7` | `0.2701` (`47/174`) | `0.4562` | `0.2553` (`n = 47`) | `0.0117` |
| `m_obs >= 8` | `0.3276` (`38/116`) | `0.4915` | `0.1026` (`n = 39`) | `0.0011` |

At `m_obs = 2–4`, ancient trios follow the analytical intact-haplotype curve closely (`0.140` vs `0.125` and `0.255` vs `0.250` at `m_obs = 2`). Above `m_obs = 4`, `T_1` plateaus near `0.27–0.33` and apparent `both_parents_nc` stops decaying at `10%–25%`, because large connected rare clusters (`m = 5–20`) represent overlapping graphs of pairs in which any individual carrier typically carries only a `3–4`-marker sub-haplotype (`m_eff ~ 3–4`). Separately, decomposing `P <= 0.05` parents with single minor calls isolates **single-parent pseudohaploid dropout (`1+0`: `20/183 = 10.9%`)** from **opposite-parent *trans*-phase assembly (`1+1`: only `2/6` globally, `0/0` in Study 73 regional markers)**, indicating that *trans*-phase chimeras are rare. `UDG = minus` trios (`any_udg_minus`) show no excess `T_0` (`0.00185` vs `0.00253` treated on rare clusters; `0.00109` vs `0.00181` on `local_combination`).

![Figure 1: Pseudohaploid Mendelian curve and trio ladder](figures/fig1_mendelian_and_pseudohaploid.png)

---

## 3. Module 2 — Empirical Dissolution of the `28` Wired Biographies

Across all `28` individual definitions (`25` `Global`, `3` `WestEurasia`, counting `hpat_` rows once each and excluding aggregate rows in [`outputs/module2_biography_dissolution.tsv`](outputs/module2_biography_dissolution.tsv)) loaded from history graph `f7734405`, `19` definitions lack any directed parent carrying components on `>= 2` chromosomes in this Holocene/Medieval pedigree cohort, while the `9` active definitions (`8` global plus Western Eurasian Carpathian `hpat_685c92bd9ef3`) contribute `554` parent `>= 2` transitions (`506/1,587 = 31.9%` parental chromosome retention, with individual families contributing across multiple definitions) and `120` parent `>= 4` transitions (Figure 2A; selected biographies and pooled totals below):

| Biography (chroms) | PC parent `>= 2`: child stays `>= 2` | PC chrom retention (`>= 2`) | PC parent `>= 4`: stays `>= 4` / drops `< 2` | Trio with both parents meeting threshold (`both >= 2`): child `>= 2` (ret.) | Trio mixed (`1 >= 2, 1 = 0`): child `>= 2` (ret.) | Full-sib `>= 2` discordance (Jaccard) | `3`-gen `G0 >= 4`: `G2 >= 4` / `< 2` w/ survivor |
|---|---:|---:|---:|---:|---:|---:|---:|
| Carpathian `hpat_685c92bd9ef3` (`16`) | `56/100` (`56.0%`) | `34.7%` (`113/326`) | `13/33` / `10/33` | `5/7` (`35.5%`) | `8/14` (`34.1%`) | `61.8%` (`81/131`; `0.203`) | `7/20` / `4/20` |
| Persistent `hpat_e7a7b55f1bc9` (`16`) | `52/95` (`54.7%`) | `35.3%` (`90/255`) | `4/14` / `5/14` | `5/5` (`70.0%`) | `6/14` (`23.3%`) | `58.1%` (`68/117`; `0.203`) | `2/9` / `2/9` |
| Global `hpat_3730864017d9` (`16`) | `50/90` (`55.6%`) | `35.2%` (`92/261`) | `7/15` / `5/15` | `7/9` (`42.1%`) | `6/23` (`15.3%`) | `58.5%` (`69/118`; `0.198`) | `3/10` / `1/10` |
| Global `hpat_569d98e75378` (`12`) | `38/70` (`54.3%`) | `29.8%` (`57/191`) | `2/11` / `5/11` | `2/2` (`54.5%`) | `2/12` (`12.5%`) | `61.9%` (`65/105`; `0.231`) | `2/9` / `0/9` |
| Global `hpat_cf7b47cd6965` (`16`) | `28/63` (`44.4%`) | `28.5%` (`53/186`) | `2/16` / `7/16` | `1/2` (`50.0%`) | `1/10` (`8.7%`) | `63.4%` (`64/101`; `0.242`) | `2/10` / `0/10` |
| **Pooled `28` biographies** | **`271/554` (`48.9%`)** | **`31.9%` (`506/1,587`)** | **`33/120` / `51/120`** | **`21/26` (`80.8%`; `47.8%`)** | **`24/90` (`26.7%`; `18.0%`)** | **`63.2%` (`525/831`; `0.218`)** | **`17/96` / `12/96`** |

- **Parental carriage governs persistence across births:** When both parents clear `>= 2` chromosomes, `80.8%` (`21/26`) of children still clear `>= 2` (`47.8%` chromosome retention), whereas when one parent clears `>= 2` and the other carries `0`, child recovery drops threefold to `26.7%` (`24/90`; `18.0%` retention)—measuring what the parents carried while leaving marriage origins to separate evidence. Even among full siblings sharing the same parents, one sibling clears `>= 2` while the other falls below `>= 2` in `63.2%` (`525/831`) of pairs (`69.0%`, `176/255` at `>= 4`, and `80.0%`, `44/55` on Carpathian `9ef3`).
- **Dissolution without extinction across 3–4 generations:** Across `96` three-generation chains (`G0 >= 4`), only `17` (`17.7%`) remain `>= 4` in `G2` (`3/20 = 15.0%` by `G3` in four-generation chains), whereas `12` (`12.5%`; `4/20` on Carpathian `9ef3`) fall below `2` chromosomes while retaining at least one individual chromosome from `G0`. *(On `hpat_685c92bd9ef3`, raw `G0 -> G1` retention `14.4%` sits below `G0 -> G2` `30.3%` because repeated intermediate `G1` parents at Rákóczifalva/Kunszállás are weighted across multiple grandchildren whose other parent also carries local `9ef3` chromosomes.)*
- **Sharp cemetery boundary across the Avar Vienna Basin and Tisza Plain ([`outputs/module2_carpathian_site_breakdown.tsv`](outputs/module2_carpathian_site_breakdown.tsv)):** On `hpat_685c92bd9ef3`, `Kunszállás` (`27/37` `>= 2`, `11/37` `>= 4`, max `9`) and `Leobersdorf` (`24/43` `>= 2`, `7/43` `>= 4`, PC retention `39.7%`) carry dense multi-generation constellations, `Rákóczifalva` sits intermediate (`27/162` `>= 2`, `4/162` `>= 4`, PC retention `18.6%`), and European-ancestry neighbor `Mödling`—20 km from Leobersdorf—records **`0/118`** (`max = 1`) across `101` directed parent–child pairs (matching `Niederwünsch`, `1/71`).

---

## 4. Module 3 — Sex-Biased Entry and Trio Parental Chromosome Labeling

Evaluating independent mother–father couples (`n = 86` total, `1` row per couple) with explicit call-fraction matching (`|cf_f - cf_m| <= 0.10`, [`outputs/module3_sex_biased_entry.tsv`](outputs/module3_sex_biased_entry.tsv)) separates uniform assumptions from actual cemetery heterogeneity:

- **No statistically significant sex bias on Carpathian Avar biographies or outside-Europe rare markers:** Across the `4` Avar cemeteries pooled, `hpat_685c92bd9ef3` is balanced (`12` father-higher vs `12` mother-higher couples, `sign p = 1.0`; `cf`-matched `n = 19`: `6` vs `7`, `Wilcoxon posterior p = 0.98`), with small single-site contrasts (`Kunszállás` `4/4` mothers vs `1/4` fathers `>= 2`; `Leobersdorf` `3/3` fathers vs `2/3` mothers). Outside-Europe (`24` vs `18` patrilocal, `cf`-matched `13` vs `13`, `sign p = 1.0`) and East-Eurasian/Steppe Study 73 rare markers (`cf`-matched `12` vs `8`, `sign p = 0.50`) show no maternal excess. The `chr20` Siberian and `chr21` NE Asian branch clusters have too few discordant couples (`1` and `0`) to test sex bias in couples.
- **Exploratory maternal lean on site-rare (`< 10%`) `local_combination`s in patrilocal cemeteries:** Across the `7` patrilocal cemeteries (`52` couples), mothers carry more site-rare `local_combination`s than fathers (`4.69` vs `3.90`, `23` vs `14` couples, `180` vs `150` strict discordant loci, `Wilcoxon count p = 0.058`). Restricting to `29` strictly `cf`-matched couples (`cf = 0.741` fathers vs `0.733` mothers) retains the direction (`5.17` vs `4.14`, `14` vs `8` couples, `107` vs `85` loci, `Wilcoxon count p = 0.052`, `Wilcoxon posterior p = 0.026`). Because Module 3 conducts multiple exploratory comparisons, this single nominal `p = 0.026` result is logged as an exploratory lead consistent with regional female exogamy rather than a confirmed effect.
- **Unphased parent-of-origin chromosome labeling (`140` M+F trio children, [`outputs/module3_trio_parental_labeling.tsv`](outputs/module3_trio_parental_labeling.tsv)):** Nuclear trios uniquely assign parent-of-origin (`paternal_only` vs `maternal_only`) to **`23.1%`** (`68/295`: `42` paternal, `26` maternal) of child-carried Study 73 regional markers, **`7.7%`** (`69/895`) of `local_combination`s, and **`8.8%`** (`27/308`) of biography constituents without diploid phasing—hitting the pseudohaploid carrier-parent detection ceiling (`~25%` detected, `56.3%` single-allele/ambiguous parent, `19.3%` zero-minor parent dropout). Six trio children carry distinct or multi-region paternal vs. maternal Study 73 streams—for example `RKF148` and `RKF155` at Rákóczifalva (each pairing a uniquely paternal `Europe_and_PonticSteppe` marker with a uniquely maternal `East_SE_Asia` marker) and `KFJ012` at Kunszállás (paternal `East_SE_Asia` paired with maternal `Siberia_FarEast` and `Americas`-peaking markers).

---

## 5. Module 4 — Cross-Scale `ibd_clade` Physical Integrity Across Meiosis Depth

Across `10,815` pedigree `ibd_clade` cores and `13,409` attached `short_ld` templates (`cf >= 0.50`, [`outputs/module4_cross_scale_integrity.tsv`](outputs/module4_cross_scale_integrity.tsv), Figure 2B):

- **Shared cores beat unshared controls across every relationship tier:** Directed parent–child (`0.2748` interior, `0.2858` flank vs `0.1945` unshared; `+8.0` to `+9.1 pp`), full siblings (`0.3339` interior, `0.3373` flank vs `0.1787` unshared; `+15.5` to `+15.9 pp`), and grandparent–grandchild pairs (`0.2560` interior, `0.2920` flank vs `0.1208` unshared; `+13.5` to `+17.1 pp`).
- **One-meiosis linkage vs. multi-meiosis flanking decay:** Our pre-registered check expecting `interior > flank` on 1-generation parent–child pairs did not hold (`0.2748` vs `0.2858`) because a single meiosis averages `100 cM` between crossovers, keeping `0–2.5+ cM` flanks physically linked to the shared chromosome. Once `2+`-degree pedigree relatives sharing an `ibd_clade` core are evaluated (`distant_ped_shared_core`, `26,114` interior and `26,901` flank comparisons), concordance decays monotonically with distance from the core: **`0.2346`** interior (`6,126/26,114`) > **`0.2322`** `0–1 cM` (`1,600/6,892`) > **`0.2296`** `1–2.5 cM` (`1,558/6,787`) > **`0.2278`** `> 2.5 cM` (`3,012/13,222`), mirrored in strict agreement (`0.0835 > 0.0828 > 0.0805 > 0.0766`).
- **Parental copy separation inside `110` two-sided trio children:** On `ibd_clade` cores shared exclusively with one parent, attached `short_ld` templates match the transmitting parent over the non-transmitting parent both inside the core (`0.2534` [`611/2,411`] vs `0.2010` [`390/1,940`], `+5.24 pp`) and on its flanks (`0.2511` [`648/2,581`] vs `0.2060` [`436/2,116`], `+4.51 pp`).

![Figure 2: Multi-chromosome biography dissolution and cross-scale ibd_clade integrity](figures/fig2_biography_dissolution_and_cross_scale.png)

---

## 6. Verification and Reproduction

Run the standalone standard-library verifier locally (checks all 9 input SHA-256 pins, exact SHA-256 checksums of all 8 output TSVs, zero-leakage pedigree invariants, trio partition sums, positive control flags, and absence of hardcoded private paths):

```sh
python3 -B verify.py
```

To reproduce the primary and repeat builds on Linux (verified byte-identical across `--workers 8` [`90.5 s`] and `--workers 4` [`135.5 s`] using Python `3.13.18`, NumPy `2.5.5`, Discovery `0.5.0 / 0.2.6 / 0.9.0`, and `git archive` of `genetic-pattern-atlas` commit `bbc951a`):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONPATH="$ATLAS_BBC951A_SNAPSHOT"
nice -n 15 python3 -B run_pedigree_transmission.py \
  --store "$ATLAS_STORE" \
  --panel-dir "$PANEL_DIR" \
  --release-dir "$RELEASE_DIR" \
  --history-dir "$HISTORY_GRAPH_F7734405" \
  --study73-tsv "../73_regional_lineage_markers/outputs/all_rare_haplotypes.tsv" \
  --out-dir outputs \
  --workers 8
```
