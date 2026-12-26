# Flagship Cemetery & Multi-Site Network Dossiers (`genetic-networks` Release `d161a081`)

Structured, source-cited historical and bioarchaeological dossiers for the `12` largest distinct connected components in `genetic-networks` release `d161a081`. Exact quantitative inventories sit in [outputs/flagship_cemetery_dossiers.tsv](outputs/flagship_cemetery_dossiers.tsv); companion components belonging to the same cemeteries are noted inline rather than duplicated. All lineage counts reflect observed branches in `context/merged/lineages.jsonl` and measured links in `merged.jsonl`.

---

## 1. Mödling–An der Goldenen Stiege & Csokorgasse (Vienna Basin Avar, `n = 275`)

- **Graph footprint:** Rank `#1` component (`275` people, `673` linked pairs, `2` sites, `16` cross-site pairs; `223` Mödling, `52` Csokorgasse; `c. 700–725 CE`; `154 M`, `121 F`).
- **Primary source:** Wang et al. *Nature* 2025 (`doi:10.1038/s41586-024-08418-5`).
- **Historical & demographic context:** Excavated on the western margin of the Avar Khaganate in Lower Austria and Vienna, Mödling and Csokorgasse represent large, multi-generation frontier settlements bridging late antique European and steppe-derived populations. Unlike East Asian-ancestry Avar elite sites such as Leobersdorf (`#3`), Mödling–Csokorgasse preserves broad paternal diversity (`70` distinct Y-chromosome branches across `154` typed males, led by `E-BY4518` [`13`], `R-YP4647` [`12`], `I-CTS10228` [`7`], and `R-M417` [`7`]) alongside high maternal diversity (`138` mtDNA branches across `271` typed individuals, led by `T1a1` [`9`], `H5e1` [`8`], and `U3b` [`8`]). The `16` measured links connecting Mödling and Csokorgasse capture inter-community marriage and migration across the southern Vienna Basin within a few generations.
- **Pedigree & metadata priorities:** `53` AADR parent–child pairs sit inside this component, including the self-contradictory AADR pair `MGS016.AG × MGS314.AG`, where sibling links (`MGS021`, `MGS141`) lock `MGS016` as mother of `MGS314`. AADR carries `0` osteological age-at-death entries for these burials, and `8` `jewish`-owned Mödling profiles lack `birth` rows in `pedigrees.jsonl`; backfilling published age classes and missing `birth` records is a top Phase 2–3 priority.

## 2. Rákóczifalva–Bagi-földek (Great Hungarian Plain Avar, `n = 131`)

- **Graph footprint:** Rank `#2` component (`131` people, `368` linked pairs, `1` site; `c. 585–832 CE`; `77 M`, `54 F`). Three additional components at the same cemetery appear in the top `15` (`#8` `n = 25`, `#14` `n = 13`, `#15` `n = 13`), bringing total connected cemetery coverage to `182` people across four kin clusters.
- **Primary source:** Gnecchi-Ruscone et al. *Nature* 2024 (`doi:10.1038/s41586-024-07312-4`).
- **Historical & demographic context:** Rákóczifalva sits on the Tisza floodplain in central Hungary and spans the Early through Late Avar periods. The largest component exhibits strong patrilocal social organization: `74/77` typed males carry `J` subclades (dominated by `J-BY78446` [`27`] and `J-CTS11760` [`24`], with `J-Z631` [`7`] and `J-P58` [`4`]), whereas `101` typed individuals span `58` mtDNA branches (`D4j+16311` [`5`], `T2c1d` [`5`], `K1b2a2` [`4`], `J2a2a` [`4`]). This asymmetry reflects multi-generation male residential continuity paired with systematic female exogamy and documented levirate partnerships in the source study.
- **Pedigree & metadata priorities:** Almost every individual (`130/131`) carries osteological age-at-death metadata, and `77` AADR parent–child pairs lie inside the main cluster (`24` more in `#8`). Phase 1B traced all `7` `DATE_INVERTED` flags here to upstream AADR `BCE`-for-`CE` typos on `RKC012`, `RKC021`, `RKC033`, and `RKF172`, while isolating `10` alphabetical-sort inversions where subadults/infants were placed in the parent slot and `1` ambiguous maternal/sex-role pair (`RKF038.AG × RKF235.AG`) queued for Phase 2 check.

## 3. Leobersdorf (Lower Austria Avar, `n = 81`)

- **Graph footprint:** Rank `#3` component (`81` people, `185` linked pairs, `1` site; `c. 725 CE`; `48 M`, `33 F`).
- **Primary source:** Wang et al. *Nature* 2025 (`doi:10.1038/s41586-024-08418-5`).
- **Historical & demographic context:** Situated just `~20 km` south of Mödling in the Vienna Basin, Leobersdorf presents a sharply contrasting demographic signature. Almost every typed male (`47/48`) belongs to Northeast Asian-derived haplogroup `C` (`C-F3830` [`17`], `C-F11330` [`13`], `C-F9721` [`6`], `C-F1756` [`5`]), whereas `81` typed individuals span `41` maternal lineages mixing East Eurasian (`D4m2a` [`5`], `C` [`4`], `D4j5a` [`4`]) and West Eurasian (`H` [`5`], `H1` [`4`], `U4b1b1` [`4`]) branches. Together with Mödling, Leobersdorf illustrates how endogamous steppe-ancestry patrilines and European-ancestry neighboring communities coexisted under Avar political authority with minimal male gene flow between adjacent cemeteries.
- **Pedigree & metadata priorities:** Contains `12` AADR parent–child pairs, `0` AADR age-at-death entries, and `8` `jewish`-owned profiles missing `pedigrees.jsonl` `birth` rows.

## 4. Niederwünsch (Saxony-Anhalt Medieval Slavic/Germanic, `n = 71`)

- **Graph footprint:** Rank `#4` component (`71` people, `205` linked pairs, `1` site; `c. 1100 CE`; `34 M`, `37 F`), paired with companion component `#7` (`n = 25`, `43` pairs) at the same cemetery (`96` linked people across two clusters).
- **Primary source:** Gretzinger et al. *Nature* 2025 (`doi:10.1038/s41586-025-09437-6`, Poseidon `2025_Gretzinger_SlavicPeriod`).
- **Historical & demographic context:** Located along the Saale–Elbe medieval frontier in Saxony-Anhalt, Niederwünsch captures an early-to-high medieval rural community during the post-Slavic integration of eastern Germany. Paternal lineages in the main component concentrate completely within `R1a` (`34/34` typed males across `5` nested `R1a1a1*` branches, led by `R1a1a1b1a2b3a4a2~` [`16`] and `R1a1a1b1a2b3a~` [`7`]), while maternal lines disperse across `34` branches (`H11a` [`6`], `H3+152` [`4`], `H1c+152` [`3`]). Earlier screening in `slavic_period` rescued `40` damage-affected transversion-verified links inside Niederwünsch and flagged `4` cross-site `Niederwünsch ↔ Steuden` Stage-2 leads.
- **Pedigree & metadata priorities:** Because `slavic_period` entered via Poseidon rather than AADR, `0` parent–child arms and `0` osteological ages are currently attached; Phase 2 `first_degree_review` and paper-table backfill of age-at-death can recover a large directed pedigree directly from measured links.

## 5. Guam Latte Period (Mariana Islands, `n = 30`)

- **Graph footprint:** Rank `#5` component (`30` people, `58` linked pairs, `1` island cohort; `c. 1348–1567 CE`; `15 M`, `15 F`), alongside companion component `#22` (`n = 10`, `22` pairs).
- **Primary source:** Liu et al. *Science* 2022 (`doi:10.1126/science.abm6536`).
- **Historical & demographic context:** Dating to the late pre-contact Latte Period prior to sustained Spanish colonization of the Marianas, this CHamoru cohort shows one of the strongest maternal bottlenecks in the entire network: `29/30` individuals carry mtDNA `E2a` (with `1` `E1a1b`), while `13/15` typed males carry `O-BY164485` (`11`) or `O-Y45112` (`2`), alongside single `S` and `M-P87` lineages reflecting Papuan-associated paternal input into Micronesia.
- **Pedigree & metadata priorities:** AADR leaves `site` blank (`?`) across all `30` rows and records only `2` parent–child pairs; backfilling exact Guam excavation localities (e.g., Ritidian, Naton Beach) from Liu et al. (2022) supplementary tables will restore spatial resolution.

## 6. Medieval European Jewish Network — Erfurt, Norwich & Tàrrega (`n = 29`)

- **Graph footprint:** Rank `#6` component (`29` people, `93` linked pairs, `5` localities across `3` countries, `32` cross-site pairs; `c. 1200–1348 CE`; `13 M`, `16 F`). Spans `20` Erfurt (Germany), `6` Tàrrega *Les Roquetes* mass-grave pits (`FS164`, `FS166`, `FS54`, Catalonia), and `3` Norwich Chapelfield well burials (England).
- **Primary sources:** Waldman et al. *Cell* 2022 (`doi:10.1016/j.cell.2022.11.002`), Brace et al. *Curr Biol* 2022 (Norwich), Akbari et al. *Nature* 2026, and Pallares-Vina et al. 2026 (`PRJEB107193`, Tàrrega).
- **Historical & demographic context:** This is the broadest European historical-era diaspora cluster in `d161a081`, directly connecting medieval Ashkenazi and Catalan Jewish communities separated by over `1,000 km` prior to the `1348` Black Death pogroms (Tàrrega and Erfurt's 14th-century cemetery) and the `1190` Norwich pogrom. Paternal lines are maximally diverse (`13` distinct Y branches across `13` typed males spanning `R`, `E`, `J`, `T`, and `G-PH1944`), whereas mtDNA shows the canonical Ashkenazi founder clade `K1a1b1a` (`7/26` typed individuals, including Tàrrega `ROQ12`) alongside `18` additional maternal lineages (`U1b1`, `M1a1b1c`, `L2a1l2a`, `H5c2`).
- **Pedigree & metadata priorities:** `21/29` individuals have parsed osteological ages, and `6` Tàrrega rows need country (`Spain`) standardized in the unified profile table.

## 7. Hallstatt Jura Elite Tumuli — Les Moidons, Parançot & Camp du Château (`n = 22`)

- **Graph footprint:** Rank `#9` component (`22` people, `35` linked pairs, `3` sites, `22` cross-site pairs; `c. 722–604 BCE`; `16 M`, `5 F`, `1 U (XXY)`). Spans `11` Les Moidons, `10` Parançot, and `1` Camp du Château in Bourgogne–Franche-Comté, eastern France.
- **Primary source:** McColl et al. *bioRxiv* 2025 (`doi:10.1101/2025.02.28.640770`).
- **Historical & demographic context:** Early Iron Age Hallstatt burial mounds flanking the salt-producing Jura hillfort of Salins-les-Bains (*Camp du Château*) form a tight inter-necropolis kinship web: `22/35` measured links cross between Les Moidons, Parançot, and Camp du Château. Typed males (`15`) span `6` branches dominated by `I-Y84185` (`8`) alongside `G-Y181659` (`2`), `R-L151` (`2`), and `I-Z27034` (`1`), and the cohort includes one audited `U (XXY)` individual retained deliberately as `sex = "?"` in `pedigrees.jsonl`.
- **Pedigree & metadata priorities:** `0` mtDNA calls and `0` osteological ages are currently attached in AADR/`lineages.jsonl`; checking the published manuscript supplement (once peer-reviewed) for mtDNA and tumulus grave-goods status will complete the bioarchaeological layer.

## 8. Koszyce-3 Globular Amphora Mass Grave (+ Książnice-2 & Sandomierz-78, `n = 20`)

- **Graph footprint:** Rank `#10` component (`20` people, `60` linked pairs, `3` sites in southern Poland, `2` cross-site pairs; `c. 2954–2513 BCE`; `9 M`, `11 F`). Spans `14` Koszyce-3 mass-grave burials plus `5` Książnice-2 and `1` Sandomierz-78 individuals.
- **Primary source:** Schroeder et al. *PNAS* 2019 (`doi:10.1073/pnas.1820210116`).
- **Historical & demographic context:** Koszyce-3 is an iconic Late Neolithic mass grave containing `15` Globular Amphora women, children, and young men killed by cranial trauma and buried together carefully by survivors who placed mothers beside their children. Every typed male across the entire `20`-person component (`9/9`) carries the identical paternal clade `I-FT384000` (`I2a`), while `20` typed individuals distribute across `8` mtDNA branches (`HV0a` [`5`], `J1c3f` [`5`], `K1a1b1e` [`3`], `T2b` [`2`], `H5a1` [`2`]). The `2` cross-site links extend this extended kin group into neighboring Lesser Poland and Subcarpathian Globular Amphora cemeteries.
- **Pedigree & metadata priorities:** Contains `8` AADR parent–child pairs, including the two Koszyce son/daughter swap typos resolved in Phase 1B (`RISE1170.SG -> RISE1162.SG` [`M`, mother–son] and `RISE1170.SG -> RISE1164.SG` [`F`, mother–daughter]).

## 9. Polgár–Basatanya (Hungarian Copper Age Bodrogkeresztúr, `n = 15`)

- **Graph footprint:** Rank `#11` component (`15` people, `31` linked pairs, `1` site; `c. 4175–4142 BCE`; `9 M`, `6 F`).
- **Primary sources:** Szécsényi-Nagy et al. *Nat Commun* 2025 (`doi:10.1038/s41467-025-60368-2`, `13` profiles) and Akbari et al. *Nature* 2026 (`2` profiles).
- **Historical & demographic context:** Polgár–Basatanya is the type-site cemetery of the Middle Copper Age Bodrogkeresztúr culture on the Great Hungarian Plain, long debated in European archaeology for its strict sex-specific grave orientations (men flexed on the right side, women on the left) and early copper-tool grave wealth. Unlike single-patriline steppe cemeteries, the `9` typed males here divide across `6` Y branches (`I-BY3797` [`2`], `I-PH5234` [`2`], `I-CTS10057` [`2`], `C-V20` [`1`], plus two `I2` relatives), while `15` typed individuals span `8` mtDNA branches (`H` [`4`], `H7` [`4`], `T2b+16362` [`2`]).
- **Pedigree & metadata priorities:** `6` AADR parent–child pairs are queued for Phase 2 `first_degree_review`, alongside osteological age-at-death backfill from Szécsényi-Nagy et al. (2025).

## 10. Aghitu-3 Hellenistic Cave (Syunik, Armenia, `n = 14`)

- **Graph footprint:** Rank `#12` component (`14` people, `29` linked pairs, `1` site; `c. 250 BCE`; `11 M`, `3 F`).
- **Primary source:** Skourtanioti et al. *Cell* 2025 (`doi:10.1016/j.cell.2025.07.013`, Poseidon `2025_SkourtaniotiJia_SCaucasus` / `PRJEB89747`).
- **Historical & demographic context:** Situated in the Vorotan River gorge of southern Armenia (Syunik province), the Hellenistic-era burial assemblage at Aghitu-3 Cave reveals an acutely male-skewed (`11 M`, `3 F`), single-patriline Highland Armenian kin group. Every typed male (`11/11`) falls within `R1b-Z2103` (`R1b1a1b1b` [`10`], `R1b1a1b` [`1`]), whereas the `14` typed individuals span `10` distinct West Asian and Caucasian mtDNA lineages (`K1a`, `K1a4`, `W1+119`, `U7b`, `K1a12a`, `U1a1c1`).
- **Pedigree & metadata priorities:** Added via Study 64 (`south_caucasus`) with `0` parent–child arms currently directed; Phase 2 `first_degree_review` and Y-crosswalk projection of `2025_SkourtaniotiJia_SCaucasus` ISOGG calls will map exact generational structure.

## 11. Sigatoka Sand Dunes (Fiji, `n = 14`)

- **Graph footprint:** Rank `#13` component (`14` people, `30` linked pairs, `1` site; `c. 345–650 CE`; `6 M`, `8 F`).
- **Primary source:** Feldman et al. *Cell* 2026 (`doi:10.1016/j.cell.2026.07.044`, Poseidon `2026_Feldman_Oceania`).
- **Historical & demographic context:** The Sigatoka Sand Dunes on Viti Levu represent the largest pre-European burial ground in Fiji, spanning the post-Lapita Navatu phase. Maternal diversity reflects the Austronesian "Polynesian motif" (`13/14` individuals carry `B4a1a1`, `B4a1a1a`, or `B4a1a1+152`, alongside `1` Near Oceanic `P6`), while the single typed male Y call is `O2a2b2a`.
- **Pedigree & metadata priorities:** Added via Study 64 (`oceania_isea`) with `0` directed parent–child arms and only `1/6` males currently carrying a projected Y branch; Phase 2 `first_degree_review` and Y-marker audit can resolve multi-generation family structure within the dune mounds.

## 12. Berel–Tasmola–Shilikty–Altai Iron Age Steppe Network (Kazakhstan & Xinjiang, `n = 12`)

- **Graph footprint:** Rank `#16` component (`12` people, `18` linked pairs, **`8` sites across `2` countries**, `15` cross-site pairs; `c. 789 BCE – 300 CE`; `7 M`, `2 F`, `3 U`). Spans Berel (`5`, East Kazakhstan Altai), Karashoky-1 (`2`, Central Kazakhstan Tasmola), Nurken-2 (`1`), Shilikty (`1`), Kaspan-6 (`1`), and companion Saka/Pazyryk sites extending into Xinjiang (`China`).
- **Primary sources:** Gnecchi-Ruscone et al. *Sci Adv* 2021 (`doi:10.1126/sciadv.abe4414`), *PNAS* 2025 (`doi:10.1073/pnas.2418485122`), and Ghalichi et al. *Sci Adv* 2026 (`doi:10.1126/sciadv.aef0108`).
- **Historical & demographic context:** Despite its modest size (`n = 12`), this component bridges the widest geographic footprint of any multi-site network in `d161a081`, linking elite Iron Age Saka/Pazyryk frozen-tomb burials at Berel and Shilikty to central Kazakh Tasmola kurgans and Xinjiang steppe burials across more than `1,200 km`. Paternal lineages span `R1a-Z93` (`R-YP1548` [`4`], `R1a1a1` [`1`]) and `Q1b` (`2`), while `10` typed individuals carry `9` distinct steppe and East Eurasian mtDNA branches (`U5b2a1a2` [`2`], `H6a1a`, `U4a2`, `D4e1`, `A16`, `D4j`, `D4f`), reflecting long-range elite mobility across the Iron Age Eurasian steppe.
- **Pedigree & metadata priorities:** Unify duplicate `Berel` vs. `Berel (East Kazakhstan Region, Katonkaragay District)` locality strings (`AADR` vs. `2026_Ghalichi_IAEliteNomads`), resolve `3` `U` sex labels where coverage permits, and audit long-range cross-site IBD segments under Phase 2.
