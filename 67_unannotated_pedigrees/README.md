# Study 67 — Atlas-Wide Unannotated First-Degree Pedigree Reconstruction (`67_unannotated_pedigrees`)

![Study 67 Summary](figures/study67_unannotated_pedigrees.png)

## Takeaway

Of 1,831 previously unaudited candidate pairs across 43 panels, 461 met the parent–child criteria and 510 met the full-sibling criteria. [The first export](outputs/evidence_layer.jsonl) added 281 directed parent–child relationships. Six additional directions had limited transversion support and stayed outside the export. The atlas went from 389 directed parent–child relationships in release `0974284a` to 670 in `fefae2d7`. Both releases also contained one parent–child pair with unknown direction. The [subsequent family review](#family-review-across-studies-66-and-67) checks the pair classifications against independent relationships before adding them to the pedigree.

The reconstruction unlocks de novo multi-generation family trees in Poseidon, Study 64 global, and Track B cohorts that lacked AADR `Family relations` annotations — led by a `4`-generation, `60`-edge pedigree at *Niederwünsch*, a `5`-person nuclear family at *BeiQian* (reconstructed with `0` sex/uniparental calls), a `3`-generation patriline at *Aghitu-3*, `5` directed edges at *Qulongsazha* (Tibet), `4/4` edges uniting the *Dolge njive* Hallstatt tumulus, and `9` high-ROH parent–child rescues via official `hapROH` `--roh` masking. Auditing strict full-sibling mtDNA concordance across the entire atlas simultaneously uncovered a **`17.6%` (`6/34`) mtDNA conflict rate in `2025_Gretzinger_SlavicPeriod`** (mirroring `WangHofmanováNature2025`'s `16.3%` [`16/98`], versus `1/255` [`0.39%`] across all other studies combined), weighed against five upstream AADR `1.0d` relationship misannotations, and separated `46` endogamous `2nd`-degree and `3/4` levirate-sibling pairs (including an Avar levirate union at *Leobersdorf*) from true full siblings.

---

### When can we place these families in time?

At Xingyi, M11 and M14 retain first-degree evidence. The [published burial ranges](https://doi.org/10.1126/science.adq9792) leave at least 550 years between them. Withhold the date-based direction in the export. Correcting the four separate conversions at Xingyi resolves the issue for siblings M18 and M19. At Qulongsazha a direct date for QLSZ2 makes one parent comparison feasible and the other infeasible. Use the [calendar review](../71_west_eurasian_ancient_roots/calendar_review/README.md) before assigning a historical generation to those families.

## 1. Pipeline Calibration & First-Degree Classification

1. **Zero-download candidate queue ([outputs/candidate_queue.tsv](outputs/candidate_queue.tsv), [outputs/cemetery_pedigree_gaps.tsv](outputs/cemetery_pedigree_gaps.tsv)):**
   - Enumerated `3,690` non-held, non-Study-66 candidate pairs across `458` cemeteries (`2,843` unannotated measured links, `401` AADR-labeled siblings, `299` generic `1.0d`, `147` previously unparsed AADR `(orderUnknown)` / Track B explicit parent–child pairs) plus `48` calibration controls (`24` Study 66 strict PC + `24` verified full siblings).
   - Scored `1,827` nominated pairs on the `41`-panel global `Adaptive Kinship 0.4.0` (`13,706` profiles, reusing read-only caches; `11m 58s`) and `60` pairs (`52` Track B + `8` calibration anchors) on the full `43`-panel (`13,948` profiles, in-RAM ROCm + `16`-thread BLAS with pre-computed `hapROH` masking; `9m 13s`).
   - **Calibration controls:** **`56/56`** (`24/24` PC + `24/24` SIB in `global41`; `4/4` PC + `4/4` SIB in `trackb43`) separated without overlap (`PC_CTRL` `all_delta = [-68.8, -22.3]`, `tv_delta = [-41.9, -8.1]`; `SIB_CTRL` `all_delta = [+80.6, +259.7]`, `all_mean_p2 = [0.178, 0.311]`).
2. **Official `hapROH` + `--roh` masking ([outputs/phase3_global41_haproh_summary.tsv](outputs/phase3_global41_haproh_summary.tsv), [outputs/phase3_global41_roh_masked_review.tsv](outputs/phase3_global41_roh_masked_review.tsv), [outputs/phase2_trackb_haproh_summary.tsv](outputs/phase2_trackb_haproh_summary.tsv)):**
   - Ran official `hapROH` across `40` Track B genomes (`127` `>= 4 cM` blocks) and `71` targeted `global41` genomes (`38` ambiguous/ROH-review `ov >= 25k` pairs; `676` `>= 4 cM` blocks, `29` genomes with `>= 50 cM` ROH).
   - **`9` high-ROH pairs flipped to `PC_SUPPORTED_STRONG_BOTH` after `--roh` masking:** *Dinggong* `M10.TW × M31.TW` (`261.2/68.5 cM`, `+28.5/+6.2 → -23.2/-21.3`), *Parançot* `CGG_2_023707.SG × CGG_2_023713.SG` (`0/264.8 cM`, `+5.9/-12.9 → -29.0/-35.0`), *Kowalewko* `PCA0031.SG × PCA0059.SG` (`0/278.8 cM`, `-11.4/+0.3 → -34.4/-9.5`), *Bolshoy-Oleniy-Ostrov* `BOO005.AG × NEO60.SG` (`155.1/56.3 cM`, `-7.1/+0.7 → -32.7/-11.4`), *BeiQian* `BQ4580.AG × BQ4649.AG` (`28.3/157.1 cM`, `-16.1/-0.8 → -32.1/-10.2`), two *Guam* Latte pairs (`I24255 × I24568`, `I24518 × I24579`, `122–225 cM`), *Checua* `I22317.AG.TW × I22323.AG` (`161.8/172.7 cM`), and *Collegno* `CL83.AG × CL97.AG`.
   - In contrast, *Devil's-Gate-Cave* `NEO235.SG × NEO240.SG` (`124.6/225.8 cM` ROH; AADR `mother-daughter(orderUnknown)`) remained positive (`+10.8/+24.5` masked), and the *Norwich* sisters (`SB604.SG` `355.5 cM` ROH) remained well separated from parent–child.
3. **22-Chromosome LOCO orientation & Mendelian DAG closure ([outputs/phase4_loco_orientation.tsv](outputs/phase4_loco_orientation.tsv), [outputs/study67_verified_pc_disposition.tsv](outputs/study67_verified_pc_disposition.tsv)):**
   - Ran `1,078` unconfounded 24-model 22-chromosome LOCO comparisons (`921` PC-orientation trios + `157` hold/weak resolution trios; `5m 20s` across `8` workers on `geekom`), resolving `17` dense-family `unstable_prediction` / `check_identity` parent–child holds and `29` hold full-sibling pairs while directly orienting `272` verified PC pairs at `0/22` LOCO (`all_gap >= 3.0`, `tv_gap >= 2.0`).
   - Combined with Mendelian full-sibling triangles (`1`), opposite-sex mtDNA exclusion outside the two flagged series (`7`), osteology/C14 (`3`), and iterative Mendelian propagation (`4`), **`287` pairs reached Tier-1 direction** (`281` strict `PROMOTE_DIRECTED_PC` + `6` low-TV caveat), **`168` isolated dyads** remained conservatively undirected (`RETAIN_UNDIRECTED_VERIFIED_PC`), and **`6` conflicted pairs** were held fail-closed (`HOLD_FORENSIC_REVIEW`).

---

## 2. Atlas-Wide Directed Pedigree Expansion & Forensic Findings

| Metric / Panel Group | Release `0974284a` (`384` S66 + `5` prior) | Study 67 New (`PROMOTE_DIRECTED_PC`) | Combined Atlas Directed | Key Newly Reconstructed Sites |
|---|---:|---:|---:|---|
| `slavic_period` (Poseidon) | `0` | **`+72`** | `72` | Niederwünsch (`60`, `4` gen, `16` trios), Steuden (`6`), Brücken (`3`), Obermöllern (`2`) |
| `east_asia_tibet_sw` + `plains_ne_jp_kr` | `1` | **`+22`** | `23` | Qulongsazha (`5`), BeiQian (`6`, `3` trios, `0` sex calls), Sitaimengguying (`3`), Jinlianshan (`3`), Gebusailu (`2`), Gaozhai (`2`) |
| `south_caucasus` + `oceania_isea` + `siberia` + `south_asia` + `xiongnu` + `kazakhstan` + `pacific` + `americas` + `middle_east` + `sevan` + `swahili` | `49` | **`+21`** | `70` | Aghitu-3 (`4`, `3` gen), Atsyn-Gol (`2`), Sigatoka/Bourewa/Nebira (`3`), Karasuk-3, Guam, Lapa do Santo |
| `balkans_adriatic_ia` + `late_medieval_early_modern_europe` (Track B) | `0` | **`+5`** | `5` | Dolge njive (`4/4` + `6/6` full sibs), Ahlgade 15-17 (`1`); Sandoy Church 2 (`3`-sib triad) |
| `central_europe_*` + `pontic_volga` + `iron_age_nw` + `roman_*` + `viking` + `mediterranean` + `sarmatian_wielbark` | `86` | **`+49`** | `135` | Winterbourne Kingston (`6`, `2` trios), Aesch (`4`), Niedertiefenbach (`3`), Cortijo Coracho (`2`), Parançot (`2`), Sinyukha (`2`) |
| `carpathian_migration` + `jewish` overlap | `253` | **`+112`** | `365` | Mödling (`+44`), Rákóczifalva (`+28`), Leobersdorf (`+19`), Kunszállás-Fülöpjakab (`+12`), Hajdúnánás (`+3`) |
| **Total Strict Directed `parent_child` Arms** | **`389`** (`384` S66) | **`+281`** | **`670`** (`665` S66+S67) | `0` cycles, `0` `>2` parents, `0` multi-father/mother, `0` maternal mtDNA conflicts outside the flagged series |

### Forensic Archive & Biological Catches ([outputs/study67_forensic_anomalies.tsv](outputs/study67_forensic_anomalies.tsv))

1. **Mitochondrial conflicts in candidate full siblings.** In [the 41-panel review](outputs/phase2_global41_first_degree.tsv) we excluded calibration rows and required support for sharing both copies (mean probability ≥0.15 for both all markers and transversions, minimum adjusted ratio ≤0.80). Joining the qualifying sibling pairs to the [source records](outputs/candidate_queue.tsv) gives 6 conflicts in 34 comparable pairs in [Gretzinger et al.](https://www.nature.com/articles/s41586-025-09437-6), 16 in 98 in [Wang et al.](https://www.nature.com/articles/s41586-024-08418-5) and one in 255 in the remaining series. Another 7, 6 and 71 pairs respectively lack comparable calls. Pairs can share a relative. The discrepancy could involve an assay label, a lineage assignment or the inferred relationship. Check the original records before using a mitochondrial mismatch to exclude a mother. The five Niederwünsch mothers flagged separately were NDW019, NDW022, NDW160, NDW086 and NDW099.
2. **Y-DNA macro-clade holds (`3` pairs) & subclade auto-Y jitter (`13` pairs):** At *Rathewitz*, `RTW003 × RTW012` (`-39.32/-37.32`, both `M`) carries `E-S2979` vs. `R-U106` and distinct mtDNA (`J2a1a1a` vs. `H5`), held under `Y_DNA_MACRO_CONFLICT_HOLD`; at *Leobersdorf*, `LEO100.AG` carries an automated basal `A-Y23655` call despite being father–son with `C-F11330` (`LEO056.AG`) and `C-F3830` (`LEO102.AG`). Thirteen additional `M × M` pairs (led by *Mödling* `MGS253.AG` under `T-CTS2214` and `MGS139.AG` under `R-Z645`) show within-subclade auto-Y terminal jitter.
3. **Five upstream AADR `1.0d` relationship misannotations refuted autosomally:** *Tochak McGrath* (Alaska) `I5319.SG × I5320.AG` (`father-son(orderUnknown)` → `all_three_full_sibs +I5321.AG`, `gap = +150.8/+144.2, 0/22 LOCO`); *Devil's-Gate-Cave* `NEO235.SG × NEO240.SG` (`mother-daughter(orderUnknown)` → `+10.8/+24.5` IBD2 even after ROH masking); *Leobersdorf* `LEO055.AG × LEO056.AG` (`siblings` → `2nd`-degree grandmother–grandson via `LEO100.AG`, `+488.4/+255.8`, `p2 = 0.0037`); *Leobersdorf* `LEO022.AG × LEO117.AG` (`sisters` → `2nd`-degree / paternal half-sisters, `p0 = 0.488`, `mt = B2b1` vs. `F1b1e`); and *Cambridgeshire* `cambridgeshire934.SG × cambridgeshire952.SG` (`sibUNKlings` → `-4.28/-0.97` parent–child candidate).
4. **Calibrated separation of `46` endogamous `2nd`-degree and `3/4` levirate-sibling pairs (`ENDOGAMOUS_2ND_OR_3Q_SIB`):** Requiring `p2 >= 0.15` and `min(adj) <= 0.80` separates candidate full siblings (`510` pairs after trio review) from `3/4` levirate brothers at *Leobersdorf* (`LEO049 × LEO141/144`, `adj = 0.813–0.830`, `p2 = 0.104–0.138`, explaining `LEO049 × LEO050`'s conflicting `avuncular` LOCO hold) and `8` endogamous small-deme pairs across *Aghitu-3*, *Atskuri*, *Shamanka-2*, *Checua*, *Guam*, *Tepe Guran*, *Rhirhi*, and *Sigatoka*.

---

## Family review across Studies 66 and 67

The [relationship review](outputs/relationship_review.tsv) distinguishes a pairwise call from a relationship consistent with the other measured comparisons in the family. The [additional evidence layer](outputs/relationship_evidence.jsonl) records 39 strong pairs from [Study 66](../66_historical_metadata_and_pedigrees/outputs/module_a1_final_disposition.tsv) and 168 from Study 67 as parent–child with the parent unknown. It also records 506 full-sibling pairs. Each decision applies only to the tested pair. The review adds no chromosome intervals and assigns no new parental directions.

Four of the 510 sibling calls conflict with a direct test of a parent the two siblings would have to share. At Koszyce, RISE1172 is the mother of RISE1163 and RISE1173. The [other genetic comparisons](outputs/study67_all_scored_first_degree.tsv) exclude parenthood for RISE1172 with RISE1168 and RISE1169. That leaves three proposed sibling relationships under review. At Rákóczifalva, RKF064 and RKF136 have different recorded fathers, RKF147 and RKF237. Each father's comparison with the other child also weighs against parenthood. All four original pairwise calls and their measured links remain available.

For the Alaska pair I5319 and I5320, the three-person test supports full siblings and supersedes the archived father–son label. Five other recorded relationships have more limited revisions. The Cambridgeshire pair stays unresolved because the evidence for parenthood is weak. The [forensic audit](outputs/study67_forensic_anomalies.tsv) also identifies eight mother–child mitochondrial disagreements. Each warrants a warning on both archived calls until independent evidence can identify which one is unreliable.

Run `python3 67_unannotated_pedigrees/export_relationships.py` to reproduce the additional layer, decisions and [input hashes](outputs/relationship_inputs.tsv). The original scores and directed exports remain the inputs for this retrospective review.

## Output Manifest & Verification

| File | Scope |
|---|---|
| [outputs/evidence_layer.jsonl](outputs/evidence_layer.jsonl) | `canonical-registry-v1` `role: evidence` layer (`418` `person_check` + `281` strict Tier-1 directed `parent_child` arms, `0` coordinate links) |
| [outputs/study67_verified_pc_disposition.tsv](outputs/study67_verified_pc_disposition.tsv) | Complete disposition of all `461` newly verified parent–child pairs (`281` promoted, `6` low-TV, `168` undirected, `6` held) |
| [outputs/study67_all_scored_first_degree.tsv](outputs/study67_all_scored_first_degree.tsv) | Unified autosomal classification across all `1,831` scored non-control candidate pairs (`global41` + `trackb43` + `hapROH` + `LOCO`) |
| [outputs/study67_verified_full_siblings.tsv](outputs/study67_verified_full_siblings.tsv) | `510` pairwise full-sibling calls before family review |
| [outputs/study67_forensic_anomalies.tsv](outputs/study67_forensic_anomalies.tsv) | `32` logged archive/biological anomalies (mtDNA discrepancies, Y macro-conflicts & jitter, AADR misannotations, LOCO holds) |
| [outputs/study67_cemetery_summary.tsv](outputs/study67_cemetery_summary.tsv) | Per-cemetery reconstruction summary across `260` sites (narrated in [PEDIGREE_DOSSIERS.md](PEDIGREE_DOSSIERS.md)) |
| [outputs/candidate_queue.tsv](outputs/candidate_queue.tsv) & [cemetery_pedigree_gaps.tsv](outputs/cemetery_pedigree_gaps.tsv) | Full `3,738`-pair pre-screen queue (`3,690` candidates + `48` calibration controls) across `458` cemeteries |
| [outputs/phase2_global41_first_degree.tsv](outputs/phase2_global41_first_degree.tsv) & [phase2_trackb43_first_degree.tsv](outputs/phase2_trackb43_first_degree.tsv) | Raw `Adaptive Kinship 0.4.0` first-degree HMM scores (`1,827` `global41` + `60` `trackb43`) |
| [outputs/phase3_global41_roh_masked_review.tsv](outputs/phase3_global41_roh_masked_review.tsv) & [phase3_global41_haproh_summary.tsv](outputs/phase3_global41_haproh_summary.tsv) | Official `hapROH` (`71` + `40` genomes) and `--roh` masking replay (`9` high-ROH PC rescues) |
| [outputs/phase4_loco_orientation.tsv](outputs/phase4_loco_orientation.tsv) | `1,078` unconfounded 22-chromosome LOCO pedigree comparisons (`921` PC orientation + `157` hold resolution) |
| [outputs/inputs.tsv](outputs/inputs.tsv) | SHA-256 provenance manifest |

Run standalone offline verification (including full `665`-edge combined Study 66 + Study 67 DAG and biological integrity checks):

```bash
python3 67_unannotated_pedigrees/verify.py
```
