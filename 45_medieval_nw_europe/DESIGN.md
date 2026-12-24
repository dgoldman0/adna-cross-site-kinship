# Study 45 Pre-Registration: Medieval and Early Modern Northwestern Europe (`400–1850 CE`)

**Directory:** `45_medieval_nw_europe/`
**Date frozen:** `2026-12-23` (prior to genotype decoding or pairwise kinship scoring)
**Public archive:** `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, read-only `2M` genotype matrix + `1240K` annotation table)
**Registry baseline:** `genetic-networks` pinned 17-panel release `073ec56aba7e41b30f4d0c8e9205b6fba10ceae189a7aa36d4cde8ab5125864b` plus Study 44 (`44_medieval_mediterranean`, local commit `5b0201c`)
**Toolkit pin:** `Genetic Network Discovery` (`genetic_network` + `genetic_kinship`, pin `0637720`)

---

## 1. Scientific Scope & Geographic/Chronological Boundaries

Existing European panels in `genetic-networks` cover Iron Age and Roman Northwestern/Central Europe through `399 CE` (`iron_age_nw_europe`), Early Medieval Carpathian/Danube/Volga–Ural Europe including `400–1200 CE` Germany (`carpathian_migration`), Medieval Jewish communities (`jewish`, including Erfurt and Norwich), and the Mediterranean corridor through `1850 CE` (`roman_iberia`, `roman_italy`, `roman_balkans`, `roman_anatolia`, `medieval_mediterranean`). That leaves the post-`400 CE` North Sea, English Channel, British Isles, Low Countries, and French archaeological record outside the portable autosomal graph.

Study 45 freezes and screens this contiguous **Northwestern European (`400–1850 CE`)** cohort:

1. **Focal countries (`CORE_COUNTRIES`):** `United Kingdom`, `Ireland`, `Isle of Man`, `Belgium`, `Netherlands`, `France`, `Luxembourg`, `Switzerland`.
   - Germany (`400–1200 CE`) is already owned by `carpathian_migration`, and the `1325–1346 CE` Erfurt Jewish cemetery belongs to `jewish`; keeping Germany out of the focal roster avoids splitting Erfurt or re-owning German burials while testing cross-Rhine and cross-North-Sea kinship directly via read-only German seam anchors.
2. **Chronological bounds (`400–1850 CE`):**
   - Lower bound `400 CE` closes the `400–450 CE` seam immediately after `iron_age_nw_europe` (`950 BCE–399 CE`).
   - Upper bound `1850 CE` excludes modern living reference cohorts while preserving intact 17th–18th-century historical churchyard series whose OxCal radiocarbon tails cross the post-`1650 CE` calibration plateau (Sint-Truiden Groenmarkt, Cambridgeshire, St Rombout's Mechelen).
3. **Inclusion & deduplication rules (`cohort.py`):**
   - Present in `v66.p1_2M_compatibility.aadr.patch.PUB.ind`, `is_pass(row)` (`Pass`, `PROVISIONAL_PASS`, or `MERGE_PASS`), non-damage-restricted (`not is_damage_restricted(row)`, excluding `_d` / `_pmd`), `>= 50,000` autosomal `1240k` SNPs, finite numeric BP date.
   - Deduplicated to `1` library per `Master ID` (preferring group priority, `Pass` over `PROVISIONAL_PASS`, then highest `1240k` SNP count).
   - Disjoint from all existing regional panels, from active/root profiles in `jewish.jsonl`, and from the entire Norwich Chapelfield Well Jewish cemetery (`BraceBarnesCurrBiol2022`: `SB604.SG`, `SB605.SG`, `SB606.SG`, `SB671.SG`, `SB676.SG`, all five retained as read-only `jewish_anchor` comparators so Norwich Jewish burials—including `SB604.SG`, reserved for `jewish` recovery—never enter `medieval_nw_europe` ownership or NW European allele-frequency reference pools).
   - Arm-free `jewish` comparison profiles (`18` focal burials across UK, Belgium, Netherlands, France) remain in the focal panel and retain their exact `jewish.jsonl` `review` labels for registry alignment.
4. **Read-only seam anchors (scored in `main`, excluded from `panel.jsonl`):**
   - `jewish_anchor` (`5` burials): Norwich Chapelfield Well (`SB604.SG`, `SB605.SG`, `SB606.SG`, `SB671.SG`, `SB676.SG`, `1200 CE`).
   - `ia_seam_anchor` (`21` burials): `250–399 CE` burials in `CORE_COUNTRIES` owned by `iron_age_nw_europe` (`Pons Saravi-Marxberg`, `Valkenburg Marktveld`, `Winterbourne Kingston`, `Les-Marmousets`, Orkney/Shetland, `Schipluiden`), testing continuity across the `399/400 CE` boundary.
   - `carp_de_anchor` (`98` burials): `400–1200 CE` German burials owned by `carpathian_migration` (including Lower Saxony, Schleswig, Rhineland, and Bavarian early medieval cemeteries), testing cross-Rhine and cross-North-Sea kinship directly.

---

## 2. Pre-Registered Cohort Summary & Specific Audit Targets

Metadata audit yields **`1,003` total genomes (`502,503` pairs)**:
- **`879` focal burials** across `5` represented countries (`Belgium 413`, `United Kingdom 377`, `Netherlands 35`, `Ireland 34`, `France 20`), `62` sites, and `18` publications (`854 Pass`, `24 PROVISIONAL_PASS`, `1 MERGE_PASS`; `0` missing coordinates):
  - Major cohorts include `Beneker et al. Genome Biol 2025` (`332`, Sint-Truiden Groenmarkt & Trudoplein), `Gretzinger et al. Nature 2022` (`214`, Anglo-Saxon England, Ireland, Netherlands), `Hui et al. Sci Adv 2024` (`153`, medieval/early-modern Cambridgeshire), `Sasso et al. PNAS 2024` (`41`, Koksijde Abbey, Sint-Truiden Groenmarkt, Wulpen), `Michel et al. Nature 2024` (`40`, St Rombout's Mechelen), `Margaryan et al. Nature 2020` (`37`, Viking-age Britain & Ireland), `McColl et al. 2025` (`20`, Netherlands & France including `Camp du Château`), `Akbari et al. Nature 2026` (`18`), and `Antonio et al. eLife 2024` (`5` Moselle/Metz French burials `R2055.SG`, `R2057.SG`, `R2058.SG`, `R2065.SG`, `R2066.SG` whose BAM-recovered mtDNA haplogroups already reside in Study 43's canonical `supplemental_lineages.tsv`).
- **`124` read-only seam anchors** (`5` `jewish_anchor`, `21` `ia_seam_anchor`, `98` `carp_de_anchor`).
- **`69` archive-recorded positive control pairs** (`54` focal–focal pairs + `15` within `carp_de_anchor`; `0` cross-site controls).

Pre-registered structural targets audited automatically before claiming any discovery:
1. **Shared skeletal code `S06` at Koksijde Abbey (`KOS006.SG × KOS007.SG`, `Sasso 2024`):** audited by the 22-autosome duplicate-skeleton guard.
2. **Two-publication cemetery overlap at Sint-Truiden (`Beneker 2025` × `Sasso 2024`, `343` combined burials across Groenmarkt and adjacent Trudoplein `0.26 km` apart):** checked for both cross-publication duplicates and cross-publication kindreds.
3. **Untreated (`ds.minus` / `ss.minus`) damage guard (`125` focal burials across `Margaryan 2020`, `Gretzinger 2022`, `Michel 2024`, `Martiniano 2016`):** every triggered or relaxed lead involving an untreated library is audited separately on transversions and 6-class substitution balance (`outputs/minus_tv_screen.tsv`).
4. **Molecular sex `U` annotations (`409` focal burials, primarily Kivisild shotgun series):** mapped conservatively to `?` in `evidence.jsonl`.

---

## 3. Scoring, Validation & Export Protocol

1. **22-autosome duplicate-skeleton guard (`outputs/identity.tsv`):** Compute per-chromosome mismatch rates normalized by unrelated medians across all `1,003` genomes; hold any pair with `< 22` observed autosomes, `max_ratio <= 0.65`, or `median_ratio <= 0.58` across `>= 20/22` autosomes (masking held pairs from downstream triggers and exporting `evidence = "hold"` arms).
2. **Adaptive population-structure screen (`outputs/main_fit.tsv`, `outputs/control_recovery.tsv`, `outputs/all_unannotated_triggers.tsv`, `outputs/main_leads.tsv`, `outputs/main_windows.tsv`):** Run vectorized `cross_fit` + `regional_fit` (`03_adaptive_kinship`) across all `502,503` pairs. Ordinary trigger threshold: `ratio <= 0.95`, `z >= 4.43`, `z_tv >= 2.0`. Execute forward and reverse 20-seed marker-stability scheduling replay (`>= 11/20` votes in both directions + `window_audit` requiring observed < expected mismatch on all SNPs and transversions plus both-allele sharing excess) on ALL triggers, ALL archive controls, and relaxed cross-site (`>= 10 km`, `z >= 3.5`, `z_tv >= 2.0`) and cross-publication within-site (`z >= 3.8`, `z_tv >= 2.0`) candidates.
3. **Untreated-library transversion screen (`outputs/minus_tv_screen.tsv`):** Log every triggered or relaxed lead involving any `ds.minus` or `ss.minus` library with `ratio_tv`, `z_tv`, `joint`, and 20-seed stability status.
4. **Scoped deep distant-kinship & cross-site/cross-publication audit (`outputs/distant_leads.tsv`, `outputs/distant_loco.tsv`, `outputs/distant_substitutions.tsv`, `outputs/trios.tsv`, `outputs/headline_tracts.tsv`):** Prioritize ALL unannotated cross-site (`>= 10 km`) and cross-publication leads plus top unannotated within-site moderate/distant triggers (up to `80` leads) for ungated 4-way Stage-2 pHMM (`fwd/rev × all/tv` intersection), `pedigree_model`, `Genetic Kinship` pairwise degree ladders, 22-chromosome LOCO jackknifes, 6-class substitution audits, unordered 152-history pedigree-amplified trios, and European-reference multi-chromosome tract export (`>= 25 km` validated cross-site leads).
5. **Stage 3 raw-BAM trigger rule:** Any unannotated `>= 25 km` cross-site discovery that passes 4-way pHMM and/or `Genetic Kinship` LOCO validation but remains moderate/uncertain at pseudo-haploid resolution is flagged for optional Stage 3 `GLIMPSE2` + `ancIBD` follow-up (paused under the upfront cost–benefit gate before any BAM download).
6. **Portable panel & lineage export (`outputs/panel.jsonl`, `outputs/evidence.jsonl`, `outputs/clusters.tsv`, `outputs/lineage_matches.tsv`, `outputs/trees.tsv`):**
   - Export `focal` burials (`882`) and reproducible `>= 12 cM` links (`trigger == 1`, `joint == 1`, `>= 11/20` fwd & rev votes, all/TV mismatch < expected, `both_alleles_excess == 1`, non-held, and `date_gap_yr <= 100` matching `evidence.jsonl`'s `early - 100 .. late` birth-range overlap).
   - Compare focal Y-DNA and mtDNA (auto-incorporating Study 43's `5` `PRJEB53564` French mtDNA recoveries) against the pinned `17`-panel registry (`073ec56a...`) plus Study 44 (`medieval_mediterranean`) using pinned `YFull 14` and `PhyloTree RSRS 17.2`, and extend Study 44's `trees.tsv` (`4,653` nodes) monotonically.
7. **Attribution & novelty discipline:** Check `AADR` `Family relations`, source publication kinship tables (`Beneker 2025`, `Hui 2024`, `Gretzinger 2022`, `Sasso 2024`, `Michel 2024`, `McColl 2025`, `Margaryan 2020`, `Akbari 2026`), and duplicate-skeleton signatures before describing any unannotated pair as newly discovered.
