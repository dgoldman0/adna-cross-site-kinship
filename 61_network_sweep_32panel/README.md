# Study 61 — Full 32-Panel Topology-Partitioned Global Network Sweep (`61_network_sweep_32panel`)

![Study 61 Summary](figures/study61_network_sweep_32panel.png)

## Main Findings

Expanding the full network sweep to all `32` panels in `genetic-networks` release `ca634257` (`11,510` distinct historical profiles) brings the newly added Central European Neolithic, Bronze Age, and Pontic–Volga Steppe cohorts into one kin-free ancestry framework alongside the earlier Iron Age and medieval panels. Across `11,503` genotyped individuals (`66.15M` unordered pairs) evaluated against an `8,470`-singleton reference basis, the scan recovers `32` locally supported biological links (`6` cross-site bridges and `26` within-site merges or rescues), adds `4` conservative tentative leads, and surfaces zero hidden cross-panel duplicate skeletons. The new prehistoric cohorts reshape both long-distance links and within-cemetery pedigrees while keeping the boundaries between those prehistoric panels and the rest of the network intact.

### Long-distance connections across sites and studies

The primary cross-site discovery bridges two Late Neolithic men with heavy hunter-gatherer ancestry buried `125 km` apart in northern Germany, at Ostorf in Mecklenburg and Tangermünde on the Elbe. Sequenced by separate teams years apart (*Posth et al. 2023* and *Rivollat et al. 2020*) and carrying overlapping direct radiocarbon dates in the late fourth millennium BCE, the pair retains a shared autosomal tract even when tested exclusively against pre-farming hunter-gatherers, where deep shared ancestry cannot mimic kinship. A same-site Ostorf neighbor returns zero shared signal with Tangermünde on every reference tier, while a three-way family test places the linked Ostorf man directly between his cemetery kinsman and the Tangermünde burial—pointing to active kin ties linking surviving foraging communities across the north German plain long after farming arrived.

Farther east, the blind scan recovers a published Xiongnu imperial-era tie spanning nearly `350 km` across Mongolia (*Lee et al. 2023*), connecting a woman from a local elite grave at Atsyn-Am with a high-status man buried inside the monumental Tomb 1 complex at Gol Mod 2. Because the two genomes came from separate studies (*Jeong et al. 2020* and *Damgaard et al. 2018*), the pair had remained unlinked in the network; their connection holds across three long tracts against local steppe neighbors with overlapping first-century CE radiocarbon dates.

In eastern France, an isolated Hallstatt burial from Les Moidons attaches to the sprawling Jura kindred through three separate relatives buried `2 km` away at Parançot, while another Parançot pair also links up, lifting that Iron Age tumulus community to `22` connected individuals. In the Southern Urals, two contemporary early medieval men buried roughly `200 km` apart at Uelgi and Karanayevo connect through both a shared maternal lineage and an autosomal tract.

### Fragmented cemeteries stitched into extended kindreds

Adding `1,568` prehistoric singletons to the ancestry baseline resolves family ties that regional screens had left split apart inside both the newest and oldest panels. In Switzerland, previously separate clusters inside the Late Neolithic collective dolmen at Aesch merge into one `12`-person kindred, alongside a gallery-grave link at Niedertiefenbach in Hesse. On the Great Hungarian Plain, cross-publication links join Neolithic and Copper Age family fragments at Polgár-Ferenci-hát and Polgár-Basatanya into `11`- and `16`-person pedigrees. In Bohemia, isolated Bronze Age individuals attach to families at Radovesice and Brandýsek—the latter linking a younger man across roughly `160` years of direct radiocarbon dates to an earlier pair of brothers carrying his paternal line, consistent with third-degree multi-generational descent. On the Pontic–Volga Steppe, three Yamnaya burials at Evdyk-1 coalesce into a new kindred centered on one individual, while riverine cemeteries at Ekaterinovskiy-Mys, Sakhtysh, and Murzikha-2 merge previously separate family clusters.

The same refined baseline surfaces missed relatives across earlier panels as well. At Caishichang in Xinjiang, an unlinked first-degree female–male pair sharing a maternal lineage emerges, matching an original excavation kinship note (*Kumar et al. 2022*) omitted from the public archive's relations column. In Roman-era Poland, a third woman joins an existing Kowalewko pair to complete a triad of three full sisters sharing the same maternal line. Across the Carpathian Basin and early medieval Central Europe, isolated burials attach directly into the largest Avar dynasties at Csokorgasse, Rákóczifalva, and Árkus-Homokbánya, alongside rescues at Bucy-le-Long in northern France and the Slavic-period cemetery at Brücken.

### Panel boundaries, peer-drift filters, and cautious holds

Across the full `32`-panel universe, the `22`-autosome duplicate guard flags zero real unannotated cross-panel duplicate skeletons (the lone low-overlap cross-panel flag pairs opposite-sex Mesolithic and Bronze Age burials `699 km` and `5,642` years apart). Exact cross-panel paternal and maternal lineage matches within `180` years more than double to `14,889` (`24` dual-exact `Y + mt` pairs). Yet none of the newly surfaced cross-panel dual-exact pairs, nor any autosomal candidate touching Studies 58–60 or medieval Norwich, retains support on Stage-2 validation—indicating that the new prehistoric panel boundaries hold without cross-panel spillover.

Regional ancestry-matched peer checks also filter out one peer-drift false positive: a medieval Albanian candidate at Barç drops from `27.6 cM` to `0.0 cM` when evaluated against Balkan neighbors instead of global peers and is excluded. Four remaining signals stay conservatively as tentative `arm`-only leads rather than measured links: a long shared chromosome-12 segment between an early medieval Uelgi burial and a western Siberian burial dated `500–800` years earlier at Starolybaevo (mirroring earlier diachronic Uralic ancestral haplotype sharing), a modest single-tract link between North Caucasus Maykop burials at Maryinskaya-5 and Vinsady-5 complicated by an untreated library and a `149`-year date gap, and two Armenian ties sitting on an older incompatible genetic map.

---

## 1. Release Growth, Prescreen Calibration & 32-Panel Uniparental Sweep (Part A)

Release `ca634257abef6cd5e86aad45b3ee1530655a66a6a6e558ba88ae4988dbc09c35` (`canonical-registry-v1`) adds three pre-`1200 BCE` cohorts from Studies 58–60 (`central_europe_steppe_ba` `746`, `central_europe_neolithic_ca` `704`, `pontic_volga_steppe_ba` `813`; `+2,263` profiles) plus Study 57's `isolated_connected_sweeps` evidence layer, bringing the merged registry to `11,510` distinct historical profiles (`3,431` linked pairs across `6,476` segments, `35` reviewed identity holds, `4` `role: evidence` layers). Only the `7` non-AADR Tàrrega `PRJEB107193` profiles sit outside the `11`-bundle genotype grid, leaving `11,503 / 11,510` (`99.94%`, `66,153,753` unordered pairs) scorable on a uniform `691,045`-SNP intersection (`0` raw heterozygotes).

Fitting a kin-free `3`-fold rank-`25` OOF-SVD basis strictly on all **`8,470` family-graph singletons** (`+1,568` over Study 57's `6,902`-profile basis) and projecting all **`3,033` connected profiles** (`741` components) via Wigner-damped Nyström extension (`prescreen_global.py --uniform-bundle-mask --basis-col cohort_role=isolated --save-ratio-matrix`) scores all three topologies on one consistent manifold in `673.5 s` (`med_z = -0.0104` all / `-0.0137` TV). Across `3,416` scorable built-in `merged.jsonl` links, the projection recovers **`97.1%`** at primary thresholds (`97.5%` relaxed, median `z = 31.26`), including **`99.7%`** inside `51+`-member dynasties and **`99.3%`** (`99.7%` relaxed) across the `591` links in Studies 58–60. The single cross-panel `sparse_hold`, `Falkenstein_alt.AG × WEZ74.SG`, spans `12` sparse chromosomes across opposite sexes.

Full counts and cross-panel lineage tables live in [`outputs/graph_summary.tsv`](outputs/graph_summary.tsv), [`outputs/lineage_panel_counts.tsv`](outputs/lineage_panel_counts.tsv), [`outputs/lineage_exact_180yr.tsv`](outputs/lineage_exact_180yr.tsv), [`outputs/lineage_dual_exact_180yr.tsv`](outputs/lineage_dual_exact_180yr.tsv), and [`outputs/triage/control_calibration.tsv`](outputs/triage/control_calibration.tsv):

| Metric | Study 46 (`19` panels) | Study 49 (`22` panels) | Study 53 (`27` panels) | Study 57 (`29` panels) | Study 61 (`32` panels, `ca634257`) |
|---|---:|---:|---:|---:|---:|
| Distinct historical profiles (`roots`) | 6,088 (`5,770`) | 6,463 (`6,163`) | 8,180 (`7,880`) | 9,247 (`8,947`) | **11,510** (`11,210`) |
| Autosomal sweep profiles (`unordered pairs`) | 5,898 (`17.39M`) | 6,273 (`19.67M`) | 8,173 (`33.39M`) | 9,240 (`42.68M`) | **11,503** (`66.15M`, `11` bundles) |
| Kin-free singleton basis (`connected` / `comps`) | — | — | — | 6,902 (`2,338` / `540`) | **8,470** (`3,033` / `741`) |
| Measured linked pairs (`segments`) | 2,120 (`4,700`) | 2,152 (`4,755`) | 2,379 (`4,982`) | 2,776 (`5,431`) | **3,431** (`6,476`) |
| Projected placements (`Y` [cw] / `mt`) | 5,590 (`2,101` / `3,489`) | 5,988 (`2,258` / `3,730`) | 7,865 (`3,031` [`80`] / `4,834`) | — | **11,808** (`4,477` [`270`] / `7,331`) |
| Cross-panel `<= 180 yr` exact (`Y` / `mt`) | 4,843 (`1,581` / `3,262`) | 5,775 (`1,955` / `3,820`) | 7,347 (`2,478` / `4,869`) | — | **14,889** (`5,767` / `9,122`) |
| Cross-panel `<= 180 yr` nested (`Y` / `mt`) | 73,031 | 89,008 | 149,345 | — | **293,995** (`179,103` / `114,892`) |
| Cross-panel `<= 180 yr` dual-exact (`Y + mt`) | 7 | 12 | 13 | — | **24** (`+11` new) |
| Cross-panel exact w/ BAM supp / Y crosswalk | 465 / — | — | 554 / 122 | — | **616** / **756** |

---

## 2. Selected Stage-2, Regional Local-Peer & Joint Trio Outcomes

Across `156` prioritized unaudited Stage-2 targets spanning cross-panel seams, cross-site leads, and component merges, `37` pairs return `> 0 cM` `4`-way IBD globally. All `13/13` cross-panel candidates touching Studies 58–60, all `7/7` touching Norwich, and the tested dual-exact pairs (`VK148.SG × VK491.SG`, `Aes12.AG × MX212.AG`) return `0.0 cM` and `GK = unrelated`. Regional non-minus local-peer sensitivity across `8` regional bundles—supplemented by pure pre-`4800 BCE` HG (`30` peers, `sub = 0.9874`) and Central European WHG/EN (`30` peers) checks for Ostorf–Tangermünde, all-UDG checks for Maykop, and `25` unordered `152`-history joint trios (`50` all/TV rows)—retains `36 / 37` pairs and drops *Barç* (`I13833.AG.TW × I13836.AG.TW`). Complete metrics and tract coordinates live in [`outputs/stage2/stage2_global_summary.tsv`](outputs/stage2/stage2_global_summary.tsv), [`outputs/local_sensitivity/local_sensitivity_summary.tsv`](outputs/local_sensitivity/local_sensitivity_summary.tsv), [`outputs/trios/extra_checks_summary.tsv`](outputs/trios/extra_checks_summary.tsv), and [`outputs/trios/trios_summary.tsv`](outputs/trios/trios_summary.tsv):

| Pair (`panels`) | Scope (`km`) | `4`-Way IBD (`Global → Local`, cM) | Local `GK` (`LLR all/TV`, LOCO) | Trio TV Gain (Hub) | Export Disposition |
|---|---|---:|---|---:|---|
| `OST003.AG × TGM009.AG` (`ce_neo`) | Cross-site (`125.2`, x-pub) | `62.5 → 62.5` (HG) / `119.3` (WHG) | `onlyAB_3` (`+57.2/+31.6`, `22/22`) | `+27.5` / `+41.0` (`OST003`) | Handed off to Study 62 diploid `>= 8 cM` layer |
| `ATS001.AG × DA39.SG` (`xiongnu`) | Cross-site (`348.4`, x-pub, *Lee 2023*) | `171.2 → 129.7` (`3/3`, `6/6` sub) | `onlyAB_3` (`+64.6/+62.2`, `21/22`) | — | Measured (`cross_site_udg_minus`) |
| `CGG_2_023678.SG × 023691.SG` (`ia_nw`) | Cross-site (`2.1`, Jura expand) | `132.0 → 134.1` (`3` TV 0-null) | `onlyAB_4` (`+91.2/+71.1`, `20/22`) | `+85.0` (`023678`) | Measured (`jura_expand`, 3 edges) |
| `I19117.AG × I25535.AG` (`carpath`) | Cross-site (`205.1`, `mt=N1a1a1a1a`) | `55.3 → 40.0` (`chr1`) | `onlyAB_4` (`+32.5/+36.9`, `22/22`) | `+13.7` (`I19117`) | Measured `grch37_1240k_std` |
| `C3314.AG × C3315.AG` (`xinjiang`) | Within-site (*Kumar 2022* `1st`-deg) | `771.6 → 727.8` (`4/4`, `6/6` sub) | `onlyAB_1` (`+470.8/+174.8`, `22/22`) | — | Measured `grch37_1240k_std` |
| `ARK-17.SG × ARK-36.SG` (`carpath`) | Within-site (Árkus attach) | `524.9 → 569.7` (`5/5`, `6/6` sub) | `onlyAB_3` (`+172.6/+125.4`, `22/22`) | `+149.0` (`ARK-36`) | Measured (+ `ARK-17×29` `167.4 cM`) |
| `PCA0051.SG × PCA0059.SG` (`ia_nw`) | Within-site (Kowalewko `mt=K2a`) | `326.1 → 456.0` (`3/3`) | `onlyAB_2` (`+242.0/+100.0`, `22/22`) | `+95.8` (`siblings`) | Measured (3-sibling triad) |
| `RKC022.AG × RKF150.AG` (`carpath`) | Within-site (Rákóczifalva `[164]`) | `366.8 → 365.1` (`4/4`, `6/6` sub) | `onlyAB_3` (`+114.7/+60.8`, `19/22`) | `+64.2` (`RKF150`) | Measured (+ `CSK022×035` `135.9 cM`) |
| `I32851.TW × I32868.TW` (`pv_ba`) | Within-site (Evdyk-1 Yamnaya) | `324.4 → 324.5` (`5/5`, `6/6` sub) | `onlyAB_3` (`+136.8/+72.4`, `19/22`) | `+54.6` (`I32851`) | Measured (+ `I32851×32871` `210.8 cM`) |
| `I7249.SG × I7278.SG` (`ce_ba`) | Within-site (Brandýsek `Y=R-L2`) | `271.8 → 271.3` (`4/4`, `6/6` sub) | `onlyAB_4` (`+114.2/+68.0`, `22/22`) | `+61.3` (`I7271/78`) | Measured (`160`-yr C14 `3rd`-deg) |
| `Aes1.AG × Aes12.AG` (`ce_ba`) | Within-site (Aesch merge `[5]+[6]`) | `255.9 → 255.9` (`2/2`, pure Neo) | `onlyAB_2` (`+163.6/+71.4`, `22/22`) | `+67.7` (`Aes12`) | Measured (+ `Aes18×4`, `Aes10×23`) |
| `BRC004 × BRC025` (`slavic`) | Within-site (`UDG=minus`, `Y=R-Z331`) | `191.9 → 217.8` (`2/2`) | `onlyAB_3` (`+112.9/+64.8`, `20/22`) | — | Measured (`within_site_udg_minus`) |
| `I11933.AG × I21843.AG` (`ce_neo`) | Within-site (Polgár-FH `[6]+[5]`) | `179.7 → 179.7` (`2/2`, `6/6` sub) | `onlyAB_4` (`+94.5/+57.3`, `22/22`) | — | Measured (+ Basatanya `[10]+[6]`) |
| `I19117.AG × I32779.TW` (`cm × sa`) | Cross-panel (`303.0`, `500–800 yr`) | `83.0 → 83.0` (`chr12`, `6/6` sub) | `onlyAB_4` (`+24.6/+22.0`, `22/22`) | `+13.7` (`I19117`) | `arm`-only `lead` (diachronic offset) |
| `MK5001.AG × VS5001.AG` (`pv_ba`) | Cross-site (`48.0`, `ss.minus`) | `25.2 → 25.2` (all 4 tiers) | `onlyAB_4` (`+39.6/+13.2`, `21/22`) | `+17.9` (`ESY005`) | `arm`-only `lead` (`149`-yr / `ss.minus`) |
| `I14618.AG × I14620.AG` (`sevan`) | Within-site (`grch37_armenia_offset`) | `74.8 → 74.8` (`chr6`, `6/6` sub) | `onlyAB_4` (`+100.5/+42.6`, `17/22`) | — | `arm`-only `lead` (legacy map) |
| `I19323.AG × R11536.SG` (`sevan`) | Cross-site (`117.9`, Study 24 review) | `79.4 → 79.4` (`chr11`, `203 yr`) | `onlyAB_4` (`+33.2/+20.2`, `22/22`) | — | `arm`-only `lead` (legacy map / gap) |
| `I13833.AG.TW × I13836.AG.TW` (`med`) | Within-site (Barç, Albania) | **`27.6 → 0.0`** (local collapse) | `onlyAB_4` (`+30.5/+12.3`, `22/22`) | — | **Excluded** (local-peer collapse) |

---

## 3. Portable `canonical-registry-v1` Evidence Layer (`outputs/evidence_layer.jsonl`)

[`export_evidence_layer.py`](export_evidence_layer.py) packages `31` locally validated `0/135`-null `>= 12 cM` `grch37_1240k_std` pairs (`79` measured link segments across `63` `person_check` records) plus `4` conservative `arm`-only `lead` records (`35` total pedigree arms) into [`outputs/evidence_layer.jsonl`](outputs/evidence_layer.jsonl) (`kind: "evidence_layer"`, `schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`). The `32nd` validated pair (`OST003.AG × TGM009.AG`) is superseded by Study 62's diploid `GLIMPSE2`/`ancIBD` `>= 8 cM` evidence layer (`../62_ostorf_tangermunde_whg_kinship/outputs/evidence_layer.jsonl`), which replaces Study 61's over-bridged `chr11:52–115 cM` pseudo-haploid interval with `10` diploid `>= 8 cM` tracts (`142.88 cM`) and adds `OST002.AG × TGM009.AG` (`116.24 cM`). Together with Study 62, the two layers merge with `0` map, hold, or arm conflicts against `genetic-networks` release `ca634257`.

---

## 4. Reproducibility & Verification

Run the standalone offline verification suite (zero network access, zero private paths):

```bash
python3 -B 61_network_sweep_32panel/verify.py
```

Key scripts:
- [`DESIGN.md`](DESIGN.md) & [`cohort_spec_partitioned.json`](cohort_spec_partitioned.json) — Pre-registered cohort partitioning and validation gates.
- [`sweep_lineages.py`](sweep_lineages.py) — Part A `32`-panel graph and projected uniparental lineage sweep.
- [`triage_32panel.py`](triage_32panel.py) — Three-topology duplicate-guard audit, built-in link recovery calibration, and prior-audit subtraction.
- [`build_stage2_targets.py`](build_stage2_targets.py) & [`merge_and_audit_stage2.py`](merge_and_audit_stage2.py) — `156`-target sharded Stage-2 queue assembly and `peers.tsv` drift audit.
- [`run_local_sensitivity.py`](run_local_sensitivity.py) & [`run_trios_and_checks.py`](run_trios_and_checks.py) — `8`-pool regional non-minus local-peer sensitivity, strict CE-WHG / Brandýsek / Maykop checks, and `25` unordered `152`-history joint trios.
- [`export_evidence_layer.py`](export_evidence_layer.py) — Exports [`outputs/evidence_layer.jsonl`](outputs/evidence_layer.jsonl).
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study61_network_sweep_32panel.png`](figures/study61_network_sweep_32panel.png) and [`.pdf`](figures/study61_network_sweep_32panel.pdf).
- [`verify.py`](verify.py) — Standalone offline integrity, schema, and privacy verifier.
