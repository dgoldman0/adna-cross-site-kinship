# Study 91. Population-History Triage of Predictive Mini-Y Cores and Late-Period Diploid Feasibility Audit

Sorting the newly discovered chromosomal patterns by their global ancient distributions reveals a sharp divide between the two discovery routes. Almost all patterns admitted by the geography-free scan either recur broadly across sub-Saharan Africa and outside regions, appear already before the last glacial maximum, or satisfy both criteria, whereas diploid-resolved extensions of regional pairs overwhelmingly retain their localized regional concentration. That divide explains why widening the frequency ceiling yielded many predictive cores while barely relieving sparsity in regional lineage comparisons. Screening our late-period high-coverage ancient genomes and multi-generation families on disk shows that targeted sequencing alignment checks can directly place many individual patterns onto single late-period chromosomes, yet virtually none of the local branch tests have enough late-period carriers across both opposing states—and none with independent held-out families—to justify bulk downloading for branch continuity.

The figure and tables use the original archive dates; see [late-period sample eligibility](../71_west_eurasian_ancient_roots/calendar_review/RESULTS.md#late-period-sample-and-family-eligibility) for the comparison under revised dates.

![Study 91 summary showing Study 73 population triage of admitted cores vs. diploid pair extensions, post-1 CE branch continuity feasibility across 50 branch comparisons, and nuclear-family coverage depth versus per-site DP >= 6 callability.](figures/triage_and_feasibility.png)

[Download vector figure](figures/triage_and_feasibility.pdf) · [Pre-registered design](DESIGN.md) · [Core triage table](outputs/core_triage.tsv) · [Case dossiers](outputs/case_dossiers.tsv) · [Late-period branch feasibility](outputs/late_branch_feasibility.tsv) · [Nuclear-family screen](outputs/family_phasing_feasibility.tsv) · [Offline verifier](verify.py)

## Module A. Population Triage of the `47` Admitted Cores and `67` Diploid-Resolved Pair Extensions

Applying [Study 73](../73_regional_lineage_markers/README.md)'s exact structural, Out-of-Africa (`OOA`), pre-LGM (`< -18,000 BCE`), and `12`-region / `7`-European-horizon two-copy EM classification across all `13,152` dated individuals separates the geography-free admitted cores from the diploid-resolved extensions of regional two-marker leads ([`outputs/core_triage.tsv`](outputs/core_triage.tsv), [`outputs/triage_summary.json`](outputs/triage_summary.json)):

| Definition set | Total | `deep_ooa_or_pre_lgm` | `pan_continental_diffuse` | `regional_lineage_marker` (`Tier-1` / `Tier-2`) | `structural_or_pericentromeric` |
|---|---:|---:|---:|---:|---:|
| Admitted predictive cores (`mini_y_cores.tsv`) | `47` | **`43` (`91.5%`)** | `3` (`6.4%`) | **`1` (`2.1%`)** (`1` / `0`) | `0` |
| Subset: diploid or Karasuk-3 family resolved | `10` | **`9` (`90.0%`)** | `1` (`10.0%`) | **`0` (`0.0%`)** (`0` / `0`) | `0` |
| Diploid-resolved extensions of `271` regional pairs (`33` parents) | `67` | `5` (`7.5%`) | `4` (`6.0%`) | **`58` (`86.6%`)** (`57` / `1`) | `0` |

Every marker across all `114` definitions and all `50` branch flanking pairs is a damage-safe transversion (`0` transitions), though `20 / 118` core positions in the `47` admitted cores and `36 / 133` in the `67` extensions are palindromic transversions (`AT`/`TA`/`CG`/`GC`), which are directly callable on aligned GRCh37 BAMs while excluded from strand-ambiguous `1000 Genomes` PLINK alignments.

### How geography and sample dates distinguish the `43` deep cores

The genome-wide survey required geography-free prediction of every constituent allele in turn across held-out ancient sites under Holm correction over `157,974` candidates. Widening the pooled-reference frequency ceiling from `3%` to `5%` changed which patterns the survey could detect. Of the `47` cores, `46` contain at least one allele in that band.

The two criteria for `deep_ooa_or_pre_lgm` overlap. In the catalog, `42` cores meet the geographic sharing criterion (`flag_ooa_shared`) and `28` meet the early occurrence criterion (`flag_pre_lgm_cat`). Of the `43` that qualify, `27` meet both, `15` qualify by geographic sharing alone and one by early occurrence alone. Two of those `15` also meet the early occurrence criterion in the [held-out sample](outputs/core_triage.tsv). The earliest likely carriers there are `RNI081` for `core_47b231e70a890394f209` and `RNI080` for `core_96b4995811d8283a7219`, both from Germany with a mean date of `43,925 BCE`.

That classification reshapes how the highlighted diploid cases in `MINI_Y_DIPLOID.md` should be read for population studies ([`outputs/case_dossiers.tsv`](outputs/case_dossiers.tsv)):

- **`chr2` Latvia–Serbia core (`core_8873483ad3124a05ece9`, `chr2:53,915,311–54,072,703`, `4` diploid copies across Padina, Vlasac, and Zvejnieki):** Classifies as `deep_ooa_or_pre_lgm` (`pi_em_cat_ssa = 18.5%`, `28` confident Sub-Saharan African carriers alongside `481` in Europe, `33` in Central Asia, `8` in South Caucasus, `7` in East Asia, and `7` in the Americas, plus pre-LGM carriers in both discovery and held-out splits). The `~2,790` years of Mesolithic sharing between the Baltic and the Danube form one part of a much longer history. The earliest catalog carrier is Tianyuan in China (mean date `37,615 BCE`), and the earliest held-out carrier is Vestonice13 in Czechia (`28,850 BCE`).
- **Karasuk-3 paternal transmissions (`core_12c5e0995fb5a02f04aa` `chr8`, `core_c4172644873ca7c3827b` `chr12`):** The `chr8` core (also directly resolved at Shum Laka, Cameroon `~5963 BCE`) sits at `55.2%` EM frequency in Sub-Saharan Africa (`11.7×` catalog / `8.9×` held-out) and `4.7%` outside Africa (`deep_ooa_or_pre_lgm`); the `chr12` core is `pan_continental_diffuse` (`521` confident carriers across Europe `219`, Americas `131`, Central Asia `61`, East Asia `46`, and Siberia `28`, plus held-out pre-LGM presence).
- **Buffa, Sicily `chr8` core (`core_e7d3be93c41f90cc7e92`, `I3123`, `~2171 BCE`):** Classifies as `deep_ooa_or_pre_lgm` (`pi_em_cat_ssa = 11.5%`, `pi_em_cat_nonssa = 3.5%`, `flag_pre_lgm_cat = 1`; `387` confident carriers across Europe, Anatolia, Africa, Oceania, South Caucasus, and Levant).
- **The sole regional admitted core (`core_373e0cfa98dde605a166`, `chr1:19,690,722–19,735,190`):** Classifies as a `Tier-1` `regional_lineage_marker` peaking in `Oceania_Pacific_ISEA` (`pi_em_cat_ssa = 0.0%`, `9.35×` catalog / `10.12×` held-out enrichment; `335` confident carriers led by Guam Latte, Northern Marianas Chamoru, China, Mongolia, Hungary, and Russia).

### Regional sparsity is relieved little by the `47` admitted cores, whereas `58 / 67` diploid pair extensions are genuine regional lineages

Adding the `1` regional admitted core to [Study 89](../89_mini_y_demographic_profiles/README.md)'s `93` regional mini-Ys shifts `>= 2`-chromosome carrier density on the `587` evaluation people from `80 / 587` (`13.63%`) to `83 / 587` (`14.14%`) and `>= 3` chromosomes from `43 / 587` (`7.33%`) to `45 / 587` (`7.67%`; [`outputs/sparsity_comparison.tsv`](outputs/sparsity_comparison.tsv)). Pooling all `47` admitted cores lifts `>= 2` chromosomes to `151 / 587` (`25.72%`), driven by the `43` widespread deep OOA/pre-LGM polymorphisms rather than regional markers.

By contrast, **`58 / 67` diploid-resolved extensions across `29 / 33` parent regional pair leads** replicate as `regional_lineage_marker` (`57` `Tier-1`, `1` `Tier-2`): `28` in `Europe_and_PonticSteppe` (`15` `Paleo_Meso_HG`, `7` `Slavic_Viking_Medieval_NW`, `3` `Neolithic_CA`, `2` `Steppe_BronzeAge`, `1` `Roman_Punic_Greek_Med`), `21` strictly Africa-private in `SubSaharan_Nubia_Swahili`, `6` in `Americas`, `2` in `East_SE_Asia`, and `1` in `South_Caucasus`. Notable population-study leads include:

- **Yarnton `chr7` (`core_da16e305f109c0809c19`, extending `rcl_f4b85f3fa9200db9`, `30` modern copies):** `Tier-1` regional (`Americas` peak, `5.72×` cat / `4.03×` held / `3.88×` fit, `10,331.5`-yr span, `322` confident carriers) bridging Early Holocene Russia, Indigenous Americas, Sintashta MLBA (`I1053`), Bell Beaker England (`I2445`, `I3255`), and post-`1 CE` exact matches including `NAT002` (`37.7×`, Rebun Island, Japan `1107 CE`) and `2417Q` (`5.8×`, Mexico `775 CE`).
- **True regional European hunter-gatherer and Neolithic diploid extensions:** `core_7970a71247ad25224de4` (`chr1:226.92–227.02 Mb`, `2` directly resolved ancient copies, `Paleo_Meso_HG`, `79.1×` held / `128.8×` fit, `9,864`-yr span), `core_5aba9eeb2853cb09eeba` (`chr5:135.62–136.29 Mb`, `Neolithic_CA`, directly resolved outside Atlas + `4` modern copies, `121.5×` held / `157.8×` fit), `core_aec7735cb61e9ec41685` (`chr14`, `Paleo_Meso_HG`, `29.5×` held, `10,398`-yr span), and `core_6a87135e9d820ac750af` (`chr1:26.47–26.90 Mb`, `Steppe_BronzeAge`, `20.8×` held, `10,435`-yr span).
- **High-enrichment Americas extension:** `core_013de77cf4c28d2ea744` (`chr5:164.50–164.59 Mb`, `3,795×` held-out enrichment, `10,274`-yr span) with post-`1 CE` exact hits in high-depth shotguns `Lovelock3` (`22.5×`), `Lovelock2` (`18.0×`), `IPY10` (`11.5×`, Chile), and `IL3` (`6.0×`, Peru, `fit`).

## Module B. Late-Period (`>= 1 CE`) Diploid and Post-`1000 BCE` Nuclear-Family Feasibility

### Inventory and out-of-sample independence boundary

Across `AADR v66.p1`, nearly all high-depth post-`1 CE` genomes outside the `5` `Shotgun.diploid` records already reside inside our verified 45-panel bundle ([`outputs/late_cohort_inventory.tsv`](outputs/late_cohort_inventory.tsv)):

| Late-period pool (`>= 1 CE`, non-`Shotgun.diploid`) | AADR Pass | In bundle | Distinct family components | `catalog` / `reference` / `fit` / undated | Outside bundle | `UDG` repaired / `minus` |
|---|---:|---:|---:|---|---:|---:|
| `B1`: `Shotgun >= 4.0×` | `126` | `124` | `124` | `83` / `15` / `13` / `13` | `2` | `42` / `49` |
| `B1` sub-tier: `Shotgun >= 8.0×` | `45` | `44` | `44` | `31` / `7` / `5` / `1` | `1` | `14` / `13` |
| `B2`: `1240k`/`Twist >= 4.0×` | `707` | `706` | `607` | `304` / `83` / `273` / `46` | `1` | `618` / `58` |
| `B2` sub-tier: `1240k`/`Twist >= 8.0×` | `80` | `80` | `74` | `39` / `13` / `18` / `10` | `0` | `67` / `3` |

Calling diploid genotypes from these BAMs therefore upgrades **measurement quality on existing Atlas cohorts** rather than supplying untouched post-`1000 BCE` discovery outgroups (only `3` high-depth post-`1 CE` genomes in `AADR v66.p1` sit outside the 45-panel bundle).

### Core resolution yield versus local branch continuity

- **Direct core placement (`outputs/late_core_hits.tsv`):** Even before recovering heterozygous carriers hidden by pseudohaploid random-read dropout (`12.5%` single-read recall for a `3`-marker heterozygote), the `204` in-bundle `Shotgun >= 4×` and `Capture >= 8×` late genomes already supply **`112` exact all-minor matches** (`+ 10` partial `>= 2`-minor leads) on the `47` admitted cores and **`73` exact all-minor matches** (`+ 22` partial leads) on the `67` pair extensions—including `>= 10×` late genomes on regional extensions (`NAT002` `37.7×` Japan on Yarnton `chr7`, `Lovelock3` `22.5×` and `Lovelock2` `18.0×` Nevada, `ST0027` `10.3×` Medieval Belgium `fit`, `I26765` `10.0×` Croatia, `XFLDM764` `25.9×` China and `I24502` `8.3×` Saipan `fit` on `core_373e0cfa98dde605a166`).
- **Branch continuity across `50` comparisons (`outputs/late_branch_feasibility.tsv`):**
  - **Modern-supported branches (`35` comparisons):** Only **`1 / 35`** (`core_6681c35acf416de8db28`, `chr8:91,549,399–91,555,603`) meets the continuity floor from `Shotgun >= 4×` + `Capture >= 8×` (`4` late components: `2` `conc_00` + `2` `conc_11`, plus `1` early `conc_00` at Mota Cave), and all `4` late carriers (`I1630` Armenia `10.0×`, `SSG-A2` Iceland `9.6×`, `ASZK-1` Romania `6.4×`, `SJN003` Mexico `4.7×`) belong to `catalog` (`0` in `fit` — internal re-measurement only). One additional modern branch (`core_764a24c0ca7b732a5b58` on `chr15`) could cross the floor if BAM pileup resolves a missing tag (`2` `conc_00`, `1` `conc_11` in `fit`, `1` missing-tag `8.8×` carrier). The remaining `33 / 35` show one state only (`23`) or too few late carriers (`10`).
  - **Admitted-core branches (`15` comparisons):** **`0 / 15`** meet the continuity floor directly (`2 / 15` — `core_d24ae9d0bf3240e10284` on `chr1` and `core_ec04b46b4744ae779117` on `chr3` — depend on resolving missing tags and lack early two-state diploid support; `core_8873483ad3124a05ece9` on `chr2` has `0` high-depth late carriers).
  - Even expanding to the entire `>= 4×` late pool (`706` captures + `124` shotguns), **`0 / 50`** branch comparisons achieve `>= 2` early and `>= 2` late independent (`fit`) observations on both opposing states.

### Post-`1000 BCE` nuclear families for Mendelian phasing

Screening all `95` two-parent nuclear families from [Study 13's network inventory](../13_parental_transmission/network_inventory/README.md) recovers `Karasuk-3` (`min 12.2×`, `mean 23.4×`, `P(DP >= 6) = 98.2%`) as a built-in positive control and identifies **`14` post-`1000 BCE` families at `>= 2.0×` minimum member depth** (`13` 7th–8th century CE Avar-period `fit` families at Rákóczifalva, Mödling, Leobersdorf, and Kunszállás, plus `1` Iron Age `Gaozhai` family in Yunnan; [`outputs/family_phasing_feasibility.tsv`](outputs/family_phasing_feasibility.tsv), [`outputs/family_core_hits.tsv`](outputs/family_core_hits.tsv)). Of these `14` families, **`13` carry strong parent–child minor-allele signals** on admitted or modern-branch cores—led by `RKC031 + RKC032 -> RKC035` (`min 5.73×`, `mean 6.81×`, `736 CE`, `P(DP >= 6) = 51.0%`), `RKC024 + RKC038 -> RKC028` (`min 2.24×`, `mean 6.13×`, `725 CE`, exact `3/0 -> 3/0` on `core_c4172644873ca7c3827b`), and `RKF028 + RKF042 -> RKF010, RKF218` (`min 2.11×`, carrying `core_373e0cfa98dde605a166`). However, below `~5×` (`min 2.0×–3.4×`), per-site `P(DP >= 6)` drops to `1.7%–12.7%`, so direct hard-threshold Mendelian phasing is realistic primarily for `RKC031/RKC032/RKC035` (and prehistoric `Polgár-Basatanya` at `min 3.98×`) unless genotype-likelihood trio phasing is used.

In [family_phasing_feasibility.tsv](outputs/family_phasing_feasibility.tsv), sequencing depth is tracked separately from test eligibility: [run_triage.py](run_triage.py) screens on family mean year (`mean_ce >= -1000`), bundle membership, and minimum member depth across all family members, admitting `14` families (`4` with multiple children), of which Leobersdorf Family 24 (`LEO055.AG`, `LEO056.AG`, `LEO096.AG`; minimum depth `3.232×`) carries no strong parent–child core—accounting for the `13` candidate flags without establishing chromosome-level phasing or changing the separate `0/50` held-out branch result in [late_branch_feasibility.tsv](outputs/late_branch_feasibility.tsv).

## Verification & Reproduction

All `6 / 6` unit tests (`test_triage.py`), `10 / 10` pre-registered controls (Study 73 anchors, transversion checks, allele polarity, family-component separation, and `Karasuk-3` recovery), and a worker-count determinism replay (`--workers 8` in `24.1 s` vs. `--workers 4` in `29.8 s`, byte-identical across all `9 / 9` TSVs) passed. Run the standalone offline verifier with:

```sh
python3 -BS 91_mini_y_population_triage/verify.py
```

Full computational replay instructions live in [reproduce.sh](reproduce.sh) and [outputs/inputs.tsv](outputs/inputs.tsv).
