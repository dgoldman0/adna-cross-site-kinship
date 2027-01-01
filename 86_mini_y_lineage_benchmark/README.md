# Study 86. Autosomal "Mini-Y" Rare Haplotypes vs. Regional Single Rare SNPs, Standard IBD, and PCA for Pedigree Sorting and Deep Cross-Site Lineage Tracing

## Key takeaway

Across real held-out ancient pedigrees (`621` parent–child pairs, `146` nuclear trios, `445` full siblings, `153` three-generation chains, `38` four-generation chains; `0` catalog individuals) and `1,853` held-out cross-site family representatives (`~1.72M` pairs), autosomal "mini-Y" rare haplotypes pass the pre-registered Track 1 pedigree gate (`T1_pass = True`) and miss the pre-registered Track 2 regional-purity gate (`T2_pass = False`), splitting their practical value along a sharp operational line. Compared with `969` chromosome-, region-, and frequency-matched regional single rare SNPs (`RegRareSNP_Matched`), mini-Ys break the `50%` single-SNP pseudohaploid carrier-parent dropout floor (`31.7%` vs. `54.3%` on untouched ancient DNA; `36.5%` vs. `77.2%` at `1.0%` error), maintain `3.1×` to `17.4×` higher Mendelian signal-to-noise (`T_1 / T_0`), and lift three-generation continuity (`G1 | G0 & G2`) from `51.0%` (`26/51`) to `75.0%` (`18/24`). Past the `>= 12 cM` IBD horizon (`Δt >= 500 yr`, `0` IBD), they preserve physical `0.05–0.5 cM` flanking haplotype sharing under `0.5%–1.0%` genotyping error (`z = 5.0–6.8`), where matched single rare SNPs collapse to zero (`z = -0.57`). In the cross-continental admixed quadrant where both `>= 12 cM` IBD (`0` links) and global PCA (median PC distance `~40`) fail—linking European burials to `>= 500`-year-older non-European carriers—Tier-1 (`m >= 3`) mini-Ys double matched single rare SNPs in physical flanking haplotype sharing even on untouched ancient genotypes (`+0.0223`, `z = 4.41` vs. `+0.0102`, `z = 3.12`). On clean genotypes, however, standard PCA remains stronger for couple assortative mating (`r = 0.890` vs. `0.565`) and neighboring-cemetery separation (`Leobersdorf` vs. `Mödling` AUC `0.994` vs. `0.844`), while clean regional single rare SNPs tie mini-Ys on pooled cross-site flanking IBS (`+0.0150` vs. `+0.0144`) and edge them out on clean regional PPV (`20.6%` vs. `16.4%`) and discordant-trio parent-of-origin precision (`85.7%` vs. `73.9%`).

![Study 86 benchmark figure](figures/mini_y_benchmark.png)

## Experimental design and zero-leakage split isolation

All markers, regional frequencies, and baseline models follow the pre-registered rules in [DESIGN.md](DESIGN.md) on the frozen 45-panel archive (`13,152` dated biological individuals; manifest and bundle SHA-256 digests pinned in [outputs/inputs.tsv](outputs/inputs.tsv)):

- **`reference` (`2,069` individuals):** defines `< 3%` MAF transversion eligibility (`65,451` sites) and fits the independent `10`-PC ridge PCA basis (`fit_loco_pca`).
- **`catalog` (`8,273` individuals):** fits all rare-cluster two-copy EM models and nominates regional markers across all `12` global regions (`REGIONS_12`) under identical GRCh37 structural masks (excluding pericentromeric windows, `< 0.20 cM/Mb` local deserts, and `chr17q21.31`), OOA/pre-LGM exclusion, and `>= 5×` peak-region enrichment (`>= 4.0` expected copies). This yields `969` `MiniY_All` haplotypes (`274` Tier-1 `m >= 3`; descriptive overlap `366/452` with Study 73's held-out-replicated catalog, which is never used for selection), `22,562` `RegRareSNP_All` regional single rare SNPs, `969` `RegRareSNP_Matched` single rare SNPs matched 1-to-1 within `(chromosome, peak_region)` by `catalog` frequency, and `969` unfiltered `MatchedRareSNP` controls ([outputs/cohort_qc.tsv](outputs/cohort_qc.tsv)).
- **Held-out Track 1 evaluation (`0` `catalog` individuals):** `621` directed parent–child pairs, `146` nuclear trios (`140` sex-resolved M+F trios across `86` couples), `445` full siblings, `153` three-generation chains, `38` four-generation chains, and `9,735` non-catalog same-site unrelated controls.
- **Held-out Track 2 evaluation (`0` `catalog` or `reference` individuals):** `1,853` deduplicated `fit_only` nuclear-family representatives (`1,715,878` pairs; cross-site pairs only, stratified by `Δt` into `0–500`, `500–2,000`, `2,000–5,000`, and `>= 5,000` years and compared against registered `>= 12 cM` IBD links in `merged.jsonl` and `PC1..PC10` nearest neighbors).

Both tracks run on untouched ancient pseudohaploid calls (`clean`) and under three perturbations applied identically to all genotype arrays: `0.5%` symmetric error (`err_0.5%`), `1.0%` symmetric error (`err_1.0%`), and `0.5%` fixed sites with `25%` minor-allele batch bias (`batch_0.5%`).

## Track 1: Real pedigree lineage tracking, parent-of-origin, and out-marriage sorting

### Module 1A: Mendelian fidelity, pseudohaploid dropout floor, and 3-generation continuity

On real ancient trios, a single heterozygous SNP has a `50%` physical floor on apparent carrier-parent dropout under pseudohaploid sampling because a single random read misses the minor allele half the time even with zero error. Multi-marker Tier-1 (`m >= 3`) mini-Ys pool independent pseudohaploid reads across linked sites on the same physical haplotype, breaking that `50%` floor (`31.7%`, `32/101` on `clean`) while holding Mendelian `T_1 / T_0` `3.1×` above `RegRareSNP_Matched` on `clean` and `9.7×` to `17.4×` above it under `0.5%–1.0%` error ([outputs/track1_mendelian.tsv](outputs/track1_mendelian.tsv)).

| Noise | Method | `T_0` (both NC -> child) | `T_1` (1 par -> child) | `T_2` (2 par -> child) | `T_1 / T_0` | Parent dropout | 3-gen `G1 \| G0 & G2` |
|---|---|---:|---:|---:|---:|---:|---:|
| `clean` | `MiniY_All` (`969`) | `0.00136` (`80/58,926`) | `0.2208` (`89/403`) | `1.000` (`5/5`) | `162.7×` | `46.0%` (`80/174`) | `67.7%` (`21/31`) |
| `clean` | `MiniY_Tier1` (`274`) | `0.00250` (`32/12,800`) | `0.3140` (`65/207`) | `1.000` (`4/4`) | `125.6×` | `31.7%` (`32/101`) | `75.0%` (`18/24`) |
| `clean` | `RegRareSNP_Matched` (`969`) | `0.00447` (`159/35,546`) | `0.2315` (`131/566`) | `0.600` (`3/5`) | `51.7×` | `54.3%` (`159/293`) | `51.0%` (`26/51`) |
| `clean` | `RegRareSNP_All` (`22,562`) | `0.00268` (`2,496/932,950`) | `0.2307` (`2,039/8,837`) | `0.484` (`60/124`) | `86.2×` | `54.3%` (`2,496/4,595`) | `48.6%` (`339/697`) |
| `err_0.5%` | `MiniY_All` / `MiniY_Tier1` | `0.00142` / `0.00255` | `0.2150` / `0.3100` | `1.000` / `1.000` | `151.7×` / `121.7×` | `47.4%` / `32.0%` | `69.0%` / `77.3%` |
| `err_0.5%` | `RegRareSNP_Matched` | `0.00907` (`319/35,160`) | `0.1421` (`135/950`) | `0.429` (`3/7`) | `15.7×` | `69.8%` (`319/457`) | `41.9%` (`26/62`) |
| `err_1.0%` | `MiniY_All` / `MiniY_Tier1` | `0.00155` / `0.00327` | `0.2074` / `0.2905` | `1.000` / `1.000` | `133.7×` / `88.9×` | `48.9%` / `36.5%` | `68.8%` / `76.0%` |
| `err_1.0%` | `RegRareSNP_Matched` | `0.01437` (`500/34,799`) | `0.1104` (`144/1,304`) | `0.286` (`4/14`) | `7.7×` | `77.2%` (`500/648`) | `48.2%` (`27/56`) |
| `batch_0.5%` | `MiniY_All` / `MiniY_Tier1` | `0.00137` / `0.00253` | `0.2208` / `0.3155` | `1.000` / `1.000` | `161.4×` / `125.0×` | `46.0%` / `31.7%` | `67.7%` / `75.0%` |
| `batch_0.5%` | `RegRareSNP_Matched` | `0.00479` (`170/35,520`) | `0.2322` (`137/590`) | `0.429` (`3/7`) | `48.5×` | `54.8%` (`170/310`) | `45.6%` (`26/57`) |

On real `UDG = minus` trios (`clean`), `MiniY_All` holds `T_0 = 0.00058` vs. `0.00175` for `RegRareSNP_Matched` and `0.00352` for `MatchedRareSNP`. On both `err_0.5%` and `err_1.0%`, `MiniY_Tier1` satisfies the joint Track 1A gate (`>= 2×` `T_1/T_0` and `<= 0.5×` parent dropout vs. `RegRareSNP_Matched`, giving `7.77×` / `0.458×` and `11.56×` / `0.474×`; [outputs/decision.tsv](outputs/decision.tsv)).

### Modules 1B and 1C: Discordant-trio parent-of-origin and cemetery sorting

Across the `140` sex-resolved M+F trios (`41` discordant East-Eurasian couples with `|EA_proj(F) - EA_proj(M)| >= 5.0`), external cross-site `>= 12 cM` IBD provides `0/41` (`0.0%`) parent-of-origin attributions ([outputs/track1_parent_of_origin.tsv](outputs/track1_parent_of_origin.tsv)). Both mini-Ys and regional single rare SNPs break that blind spot, but with distinct trade-offs:

- On `clean` genotypes, `RegRareSNP_Matched` labels `16/41` (`39.0%`) discordant children at `85.7%` (`18/21`) per-call precision (`14/15 = 93.3%` child majority vote), ahead of `MiniY_All` (`15/41 = 36.6%`, `17/23 = 73.9%` per-call, `9/12 = 75.0%` majority), while `RegRareSNP_All` (`22,562` SNPs) labels `35/41` (`85.4%`) children at `62.6%` (`261/417`) per-call precision (`24/30 = 80.0%` majority).
- At `1.0%` error, `RegRareSNP_Matched` drops its unique parental assignment rate across all `140` trios from `17.5%` to `9.2%` while `neither`-parent spurious calls jump from `21.9%` to `33.7%` (`39.3%` for `RegRareSNP_All`). `MiniY_All` holds `15.8%` unique assignment (`16.3%` `neither`-parent) and `85.0%` (`17/20`) discordant-trio call precision (`10/11 = 90.9%` majority), and `MiniY_Tier1` holds `20.3%` unique assignment with `12.3%` `neither`-parent calls.
- On continuous couple and cemetery sorting ([outputs/track1_outmarriage_sorting.tsv](outputs/track1_outmarriage_sorting.tsv)), standard `PC1..PC10` remains strongest: couple assortative mating `r = 0.8895` (`RegRareSNP_All = 0.7261`, `RegRareSNP_Matched = 0.5880`, `MiniY_All = 0.5651`) and `Leobersdorf` vs. `Mödling` (`20 km` apart) separation AUC `0.9941` (`RegRareSNP_All = 0.9632`, `RegRareSNP_Matched = 0.9023`, `MiniY_Post = 0.8724`, `MiniY_All = 0.8442`). Under `1.0%` error, `MiniY_All` preserves couple correlation (`0.5549`), whereas `RegRareSNP_Matched` drops from `0.5880` to `0.4188`.

## Track 2: Deep cross-site lineage tracing past the `>= 12 cM` IBD horizon

**Date correction.** The [calendar comparison](../71_west_eurasian_ancient_roots/calendar_review/RESULTS.md#how-much-time-separates-observations-of-the-same-pattern) reverses the order of Xingyi M5 and DA111 on chromosome 2. M5 was buried at least 715 years earlier. Two entries in the list of 60 comparisons also change. All eight regional test decisions stand. The estimates below describe the original calendar.

### Module 2A: Time-depth horizon and regional purity (`1,853` held-out `fit_only` reps)

Registered `>= 12 cM` IBD links across distinct sites occur `105` times within `0–500 yr` (`pair_rate = 2.96e-4`, `100.0%` same-region), fall to `3` pairs across `500–2,000 yr` (`5.4e-6`), and reach `0` pairs past `2,000 yr` ([outputs/track2_horizon_purity.tsv](outputs/track2_horizon_purity.tsv)). Past `500 yr` with `0` IBD (`1,343,474` cross-site pairs):

- `MiniY_All` links `24,537` unique cross-site pairs (`27,468` sharing events: `12,541` at `500–2,000 yr`, `10,612` at `2,000–5,000 yr`, `4,315` at `>= 5,000 yr`), and `MiniY_Tier1` links `18,280` unique pairs (`19,863` events).
- Why `T2_pass = False`: on `clean`, `RegRareSNP_Matched` achieves slightly higher `>= 500 yr` regional purity (`20.6%` peak-region PPV, `32.2%` same-`REGIONS_12` PPV across `55,463` events) than `MiniY_All` (`16.4%` peak-region, `26.4%` same-`REGIONS_12`). Two structural factors drive this gap: (1) `fit_only` is heavily European-skewed (`1,198/1,853 = 64.7%` `Europe_and_PonticSteppe` vs. `10` `SubSaharan_Nubia_Swahili` and `5` `North_Africa_Canaries`), so legitimate cross-continental links (such as Avar or Steppe Europeans sharing an East-Eurasian marker with an earlier Mongolian or Chinese burial; `30.2%` of `MiniY_All` `>= 500 yr` events) count as `same_reg12 = 0`; and (2) multi-SNP `rare_pair` haplotypes are on average older and more broadly shared across neighboring macro-regions than single rare mutations matched on global frequency. Under `err_1.0%` and `batch_0.5%`, `RegRareSNP_Matched` floods to `168,476` (`+204%`) and `94,424` (`+70%`) events while `MiniY_All` stays near `29,375` (`+7%`) and `28,143` (`+2%`), flipping `MiniY_All` ahead by `+4.1 pp` (`15.4%` vs. `11.3%`) and `+3.7 pp` (`16.0%` vs. `12.3%`) peak-region PPV—consistent gains, though below the pre-registered `+10.0 pp` PPV gate.

### Modules 2B and 2C: Independent local flanking IBS (`0.05–4.0 cM`) and the "Beyond IBD and PCA" quadrant

Masking out the marker interval (`±0.05 cM`) and comparing each `>= 500 yr`, `0`-IBD sharing pair against a `PC1..PC10`-matched non-sharing pair from the same regions and `Δt` bin directly tests whether the shared marker sits on a genuine sub-centimorgan ancestral haplotype ([outputs/track2_flanking_ibs.tsv](outputs/track2_flanking_ibs.tsv), [outputs/track2_admixed_quadrant.tsv](outputs/track2_admixed_quadrant.tsv)):

| Scope & noise | Method | `0.05–0.5 cM` common-TV IBS excess (`z`) | `0.5–1.5 cM` excess (`z`) | `1.5–4.0 cM` excess (`z`) | Diff-chr null (`z`) | `0.05–0.5 cM` rare-TV excess (`z`) |
|---|---|---:|---:|---:|---:|---:|
| All `>= 500 yr`, `clean` | `MiniY_All` | `+0.01445` (`6.86`) | `+0.00231` (`1.58`) | `+0.00075` (`0.79`) | `+0.00229` (`2.21`) | `+0.00106` (`5.66`) |
| All `>= 500 yr`, `clean` | `MiniY_Tier1` | `+0.01351` (`4.55`) | `+0.00460` (`2.05`) | `+0.00192` (`1.48`) | `+0.00128` (`0.89`) | `+0.00154` (`5.47`) |
| All `>= 500 yr`, `clean` | `RegRareSNP_Matched` | `+0.01502` (`8.16`) | `+0.00458` (`3.82`) | `+0.00184` (`2.23`) | `+0.00273` (`3.21`) | `+0.00200` (`9.60`) |
| All `>= 500 yr`, `err_0.5%` | `MiniY_All` / `Tier1` | `+0.01429` (`6.80`) / `+0.01529` (`5.13`) | `+0.00206` / `+0.00373` | `+0.00114` / `+0.00121` | `+0.00349` / `+0.00106` | `+0.00103` (`5.68`) / `+0.00105` (`3.96`) |
| All `>= 500 yr`, `err_0.5%` | `RegRareSNP_Matched` | `+0.00368` (`2.26`) | `+0.00296` (`2.83`) | `+0.00032` (`0.46`) | `+0.00388` (`5.05`) | `+0.00095` (`7.27`) |
| All `>= 500 yr`, `err_1.0%` | `MiniY_All` / `Tier1` | `+0.01274` (`5.97`) / `+0.01476` (`4.98`) | `+0.00246` / `+0.00383` | `+0.00087` / `+0.00342` | `+0.00223` / `+0.00223` | `+0.00087` (`5.15`) / `+0.00101` (`3.60`) |
| All `>= 500 yr`, `err_1.0%` | `RegRareSNP_Matched` | `-0.00080` (`-0.57`) | `-0.00216` (`-2.11`) | `-0.00133` (`-2.07`) | `+0.00379` (`5.30`) | `+0.00057` (`5.36`) |
| `EUR ↔ non-EUR`, `clean` | `MiniY_Tier1` (`n=1,544`) | `+0.02232` (`4.41`) | — | — | `+0.00337` | EA PC lift `+5.665` (`361` EUR) |
| `EUR ↔ non-EUR`, `clean` | `RegRareSNP_Matched` (`n=4,010`) | `+0.01018` (`3.12`) | — | — | `+0.00378` | EA PC lift `+4.023` (`670` EUR) |
| `EUR ↔ non-EUR`, `err_1.0%` | `MiniY_Tier1` (`n=1,646`) | `+0.01616` (`3.31`) | — | — | `+0.00309` | EA PC lift `+5.429` (`385` EUR) |
| `EUR ↔ non-EUR`, `err_1.0%` | `RegRareSNP_Matched` (`n=8,801`) | `-0.00102` (`-0.50`) | — | — | `+0.00349` | EA PC lift `+1.565` (`1,090` EUR) |

Two results stand out from this physical check:

1. **On clean genotypes across all cross-site pairs, both mini-Ys and matched single rare SNPs track genuine `0.05–0.5 cM` ancestral blocks past the `>= 12 cM` IBD horizon** (`+0.01445` vs. `+0.01502`, decaying monotonically across `0.5–1.5 cM` and `1.5–4.0 cM`). Under `0.5%–1.0%` genotyping error, however, single rare SNPs lose `75%–100%` of their common-TV flanking signal (`+0.00368` at `0.5%`, below its own different-chromosome control; `-0.00080` at `1.0%`), whereas `MiniY_All` and `MiniY_Tier1` hold `+0.0127` to `+0.0153` (`z = 5.0–6.8`).
2. **In the cross-continental admixed quadrant (`EUR ↔ non-EUR`, `Δt >= 500 yr`, `0` IBD, median PC distance `39.7`), `MiniY_Tier1` (`m >= 3`) doubles matched single rare SNPs even on untouched `clean` calls (`+0.02232`, `z = 4.41` vs. `+0.01018`, `z = 3.12`)** and holds `+0.01616` (`z = 3.31`) at `1.0%` error where matched single SNPs collapse (`-0.00102`). Representative clean Tier-1 dossiers ([outputs/track2_deep_lineage_dossiers.tsv](outputs/track2_deep_lineage_dossiers.tsv)) include `LJM3` (China, 2529 BCE) ↔ `LEO026` (Leobersdorf Avar, Austria, 725 CE; `3,254` yr, `0` IBD, `near_ibs_excess = +0.653`), `BQ4613` (China, 3350 BCE) ↔ `RKF062` (Rákóczifalva Avar, Hungary, 609 CE; `3,959` yr, `+0.500`), and `TUH001` (Mongolia, 150 CE) ↔ `RKC022` (Hungary Avar, 725 CE; `575` yr, `+0.467`), alongside deep African/trans-regional markers whose cross-continental links reflect low-frequency pre-Holocene retention when `fit_only` is heavily European-skewed.

## Positive and null control audit

Four of five control checks in [outputs/controls.tsv](outputs/controls.tsv) pass directly: strict Mendelian ordering `T_0 < UNREL_cond < T_1 < T_2` holds for both `MiniY_All` and `RegRareSNP_Matched`, `Standard_IBD12` achieves `100.0%` same-region purity at `0–500 yr` and drops `> 99%` past `2,000 yr`, and `MiniY_All` `diff_chrom_null` stays inside `|z| < 3.0` (`+0.00229`, `z = 2.21`; rare-TV `diff_chrom_null` sits at `-0.000066`, `z = -1.35`).

Two subtle control behaviors merit explicit note:

- **`NULL_T1_shuf_parents` (`pass = 0` on raw `T_1 / T_0 = 21.7`):** Shuffling parents *within* each cemetery preserves cemetery-level allele-frequency stratification across the `12` global regions (for example, pairing a Leobersdorf child with other Leobersdorf adults). Consequently, `T_1` conditions on markers present in that cemetery (`0.0771`, *below* the same-site unrelated rate `0.1086`, giving `T_1 / unrel_cond = 0.71` vs. `2.03` on real trios), while `T_0` averages across all `969` global markers (`0.00355`). All genuine kinship metrics collapse under within-site shuffling: `T_1` drops from `22.1%` to `7.7%`, `T_2` drops from `100.0%` (`5/5`) to `16.7%` (`1/6`), parent dropout jumps from `46.0%` to `84.7%`, and discordant-trio labeled children drop from `15/41` to `4/41`.
- **Small positive `diff_chrom_null` offset (`+0.001`–`+0.0038`) on common-TV IBS:** Direct re-sampling of random `fit_only` pairs against their `PC1..PC10` nearest neighbors on the single fixed `3 cM` `chr22` null block (`132` common TVs) yields `+0.0020 ± 0.0018` (`chr10` gives `-0.0023 ± 0.0020`), so re-evaluating that fixed block across `23,000` correlated pairs narrows the pair-level SE without representing linkage. Rare-TV sharing on `diff_chrom_null` remains near zero (`-0.00008` to `+0.00002`, `|z| <= 2.1`) across every method and noise level.

## Practical operational synthesis

| Question / task | Strongest tool on untouched calls | Where autosomal mini-Ys add real operational value |
|---|---|---|
| Couple assortative mating & neighboring-cemetery separation | **PCA (`PC1..PC10`)** (`AUC 0.994`, `r = 0.890`) | Only as an interpretable per-locus check; sparse mini-Ys trail PCA (`AUC 0.844`). |
| Recent cross-site kinship (`0–500 yr`) | **Standard IBD (`>= 12 cM`)** (`100%` regional purity) | IBD handles recent pedigree bridges; mini-Ys are unnecessary when `>= 12 cM` IBD is present. |
| Pedigree lineage tracking, dropout & 3-generation continuity | **Mini-Y Tier-1 (`m >= 3`) / `MiniY_All`** | Breaks the `50%` 1-SNP pseudohaploid parent-dropout floor (`31.7%` vs. `54.3%`), raises 3-gen continuity (`75%` vs. `51%`), and gives `3.1×–17.4×` higher Mendelian `T_1/T_0` across clean and noisy data. |
| Discordant-couple parent-of-origin (`0` external IBD) | **Regional rare SNPs (`clean`) / Mini-Ys (`noisy`)** | Both beat `>= 12 cM` IBD (`15–35/41` vs. `0/41`); `RegRareSNP_All` gives highest clean recall (`85.4%`), whereas mini-Ys avoid the `34%–39%` `neither`-parent noise spike at `1%` error. |
| Deep cross-site lineage tracing (`500–10,000 yr`, `0` IBD) | **Tie (`clean` all-pair flanking IBS); Mini-Y (`>= 0.5%` err & `EUR ↔ non-EUR`)** | Single rare SNPs match mini-Ys on clean pooled pairs (`+0.0150` vs. `+0.0144`) but collapse under `0.5%–1.0%` error (`-0.0008`); Tier-1 mini-Ys double single SNPs even on clean cross-continental admixed pairs (`+0.0223` vs. `+0.0102`) and hold steady under `1.0%` error. |

## Reproducibility and verification

- **Unit tests:** `test_mini_y.py` (`4/4` tests passed in `0.004 s`; Mendelian count physics, flanking-IBS rings, regional 1-to-1 SNP matching, recombination-desert masking, and noise injection).
- **Determinism:** Primary (`12` workers, `48.55 s`, `6.73 GiB` / `7,055,016 KB` max RSS) and replay (`8` workers, `56.95 s`, `6.73 GiB` / `7,055,528 KB` max RSS) runs on `geekom` produced byte-identical outputs (`cmp` exit `0`) across all `11` TSVs in `outputs/` ([runtime.tsv](runtime.tsv)).
- **Entry points:** [reproduce.sh](reproduce.sh) runs tests, scoring, and standalone stdlib verification (`python3 -BS 86_mini_y_lineage_benchmark/verify.py`); [figure.py](figure.py) regenerates [figures/mini_y_benchmark.png](figures/mini_y_benchmark.png).
