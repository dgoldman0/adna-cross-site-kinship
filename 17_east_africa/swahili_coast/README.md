# Study 17: Swahili Coast & Post-0 CE East Africa (`17_east_africa/swahili_coast`)

**Status:** Complete (`verify.py PASS`); exports standalone `schema: 1` portable panel [`outputs/panel.jsonl`](outputs/panel.jsonl) (`76` focal profiles, `5` reproducible `12 cM` links, `21` reviewed pedigree arms) and monotonic [`outputs/trees.tsv`](outputs/trees.tsv) extension (`5,581 -> 5,721` nodes, `+140`).  
**Data boundary:** Public-only `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`), pinned `26`-panel `genetic-networks` release (`d149e9c352d1...`), and `Yleaf YFull 14` / `PhyloTree RSRS 17.2` reference trees. All paths are passed via CLI flags; no private genomes or local paths appear in code or outputs.

---

## Summary of Findings

Screening all `76` unowned `Pass`/`PROVISIONAL_PASS` post-0 CE Kenya and Tanzania ancient profiles (`>= 10,000` autosomal `1240K` SNPs, deduplicated per `Individual ID` across `Brielle et al. Nature 2023`, `Prendergast 2019`, `Wang 2020`, `Skoglund 2017`, and `Lipson 2022`) alongside `35` owned Indian Ocean / Red Sea seam anchors (`middle_east` Soqotra/Iran and `nubia_kulubnarti`) and `38` admixture-spanning East African and West/South Asian background references (`149` profiles, `10,581` scored pairs) separates genuine within-town family structure from broader Indian Ocean coastal ancestry.

1. **Zero cross-town coastal kinship triggers—unaffected by Mtwapa sampling concentration:** Directly addressing the Mtwapa sampling-concentration question posed in the study proposal (`33/76` focal profiles come from `Mtwapa`), **zero cross-site focal pairs (`>= 10 km`) trigger** in either the full regional fit (`0` triggers) or the pre-registered `Mtwapa`-balanced sensitivity fit (`124` profiles, capping `Mtwapa` at `8` unrelated high-coverage burials; `0` triggers). Across all cross-site focal pairs scored in both fits (`outputs/mtwapa_sensitivity.tsv`), only one distant pair reaches `z >= 2.5` (`I0589 × I17405`, `Kuumbi Cave × Makwasinyi`, `479.3 km`, `998 yr` gap; `z = 2.51` main vs. `2.52` balanced, `ratio = 0.9775`). Shared Afro-Persian-Indian coastal ancestry across Swahili towns (`Mtwapa`, `Manda`, `Faza`, `Kilwa`, `Songo Mnara`, `Lindi`, `Zanzibar`, `Pemba`) is absorbed by the adaptive background model without creating false inter-town kinship flags.
2. **Duplicate-skeleton guard and archive control recovery:** The `22`-autosome identity audit logs `0` duplicate-skeleton holds (`1` low-coverage `21`-autosome hold on `I19393 × I24663` at Mtwapa due to one missing autosome between `10.7k` and `12.2k` SNP profiles, median ratio `0.784`, max `2.680`; `2` `close_usable` pairs in `middle_east` Soqotra anchors). On the primary screen, `15/17` scorable focal archive controls (`20` total; `26/37` including `middle_east`/`nubia_kulubnarti` seam anchors) trigger, with `5` reproducible `>= 12 cM` within-site links passing `both_alleles_excess == 1`, `date_gap <= 100 yr`, and `0` forward/reverse schedule-replay mismatches for [`outputs/panel.jsonl`](outputs/panel.jsonl) (`I7934 × I7942` at Manda; `I13873 × I13875` at Makwasinyi; `I19384 × I21475`, `I17409 × I19391`, and `I13611 × I19401` at Mtwapa; `I13872 × I13873` at Makwasinyi is retained as a `recorded` pedigree arm after `both_alleles_excess = 0` on its top window). Zero untreated `ds.minus` pairs appear among triggered or relaxed leads.
3. **Four unannotated-in-`AADR` within-Mtwapa extended-kindred links unifying an `8`-person Swahili kindred:** Scoped Stage-2 multi-method review (`outputs/distant_leads.tsv`, `outputs/trios.tsv`) across `6` unannotated focal leads identifies `4` supported within-`Mtwapa` pairs not recorded in `AADR v66.p1` `Family relations` (subject to source-paper supplementary checks):
   - **`I13611.AG × I17409.AG`** (`19/19` fwd/rev votes, `r = 0.9605`, `z = 3.99`, `z_tv = 4.07`, `date_gap = 53 yr`): `68.72 cM` `4`-way pHMM across `3` autosomes (`chr4` `27.98 cM`, `chr15` `27.61 cM`, `chr22` `13.13 cM`), `5/6` substitution classes balanced, `Genetic Kinship` `onlyAB_3` (`+135.1` all, `+50.0` TV), `22/22` LOCO, with trios linking `I19401` (`+170.5` all / `+95.1` TV over single pair) and `I19391` (`+102.4` all).
   - **`I13611.AG × I19417.AG`** (`trig = 1`, `r = 0.9414`, `z = 5.95`, `z_tv = 3.91`, `date_gap = 83 yr`): `51.18 cM` `4`-way pHMM (`chr16:74.6–125.7 cM`), `6/6` substitution classes balanced, `Genetic Kinship` `onlyAB_3` (`+80.5` all, `+25.3` TV), `22/22` LOCO, with trios centering `I13611:separate_2_3/2_2` alongside `I19401` (`+35.2` all / `+22.7` TV) and `I19417:branches_3_2` alongside `I19416` (`+45.9` all / `+11.7` TV). Together with `I13611 × I17409`, these links bridge three separate archive groups into an `8`-person Mtwapa Swahili kindred (`EA_SW001`: `I13611`, `I17409`, `I19391`, `I19393`, `I19401`, `I19416`, `I19417`, `I23550`) uniting African (`L3b1a11`, `L3e3a`) and South Asian (`M30d1`) maternal lineages with Persian/Arabian (`J-P58`, `J-Y15152`, `J-Z2331`) and `R-M198` paternal lineages.
   - **`I17412.AG × I19384.AG`** (`20/20` fwd/rev votes, `r = 0.9537`, `z = 6.83`, `z_tv = 6.06`): `51.90 cM` `4`-way pHMM (`chr16:59.1–111.0 cM`), `5/6` substitution classes balanced, `Genetic Kinship` `onlyAB_3` (`+73.8` all, `+42.7` TV), `22/22` LOCO, with `I19384` centered (`I19384:descent_3_2/reverse_3_2`, `+34.7` all / `+39.2` TV) alongside `I21475` (`EA_SW004`).
   - **`I19388.AG × I23558.AG`** (`trig = 1`, `r = 0.9071`, `z = 5.32`, `z_tv = 3.96`, sparse `15.8k` overlap): `0.0 cM` `4`-way pHMM due to low overlap, `Genetic Kinship` `onlyAB_2` (`+66.8` all, `+17.2` TV, `22/22` LOCO all, `17/22` TV), closing the `I19388/I19423/I23558` Mtwapa triangle (`EA_SW005`, trio gain `+51.3` all / `+15.2` TV).
   - *(Note: On the `indian_ocean_anchor` Kulubnarti seam, `I6324 × I6336` also re-triggers, replicating Study 47B's Stage-3 `21-S-46` discovery.)*
4. **26-panel lineage comparison & tree extension (`outputs/lineage_matches.tsv`, `outputs/trees.tsv`):** Comparing all `76` focal profiles against `8,104` historical profiles yields `813` uniparental branch matches (`768` within `180` years of possible birth, `48` exact `<= 180 yr`: `3` Y and `45` mtDNA), including exact `Y = E-M4232` (`I13872.AG`, Makwasinyi) and `mt = L2a1+143` (`I13873.AG`, `I13875.AG`, Makwasinyi) matching `1775–1850 CE` enslaved African burials in `americas` (`St. Helena`), exact `Y = J-Z2331` (`I19391.AG`, Mtwapa) and `J-Y15152` / `J-L136` / `G-P15` Indian Ocean / Mediterranean connections (`middle_east` Soqotra, `medieval_mediterranean` Sidon/Tilbeşar/Chiusi), and `mt = L3d1a1a` (`I13871.AG`) matching colonial `San José de los Naturales` (`americas`). `trees.tsv` extends monotonically from `5,581` to `5,721` nodes (`+140`).

---

## Compact Reference Table

| Metric | Value | Source |
|---|---|---|
| Total screened / focal profiles | `149` / `76` (`Kenya 62`, `Tanzania 14`) | `outputs/people.tsv`, `outputs/summary.tsv` |
| Excluded candidates (`Questionable`/`CRITICAL`/`<10k`/alt assay) | `31` | `outputs/excluded.tsv` |
| Scored pairs (`main` / `Mtwapa`-balanced) | `10,581` / `7,542` | `outputs/summary.tsv`, `outputs/mtwapa_sensitivity.tsv` |
| Cross-site focal triggers (`main` / `Mtwapa`-balanced) | `0` / `0` | `outputs/mtwapa_sensitivity.tsv` |
| Identity holds (`22`-autosome duplicate / sparse `<22`-aut) | `0` duplicate / `1` sparse (`21` aut.) | `outputs/identity.tsv` |
| Focal archive controls triggered (`scorable` / `total`) | `15/17` (`20` total) | `outputs/control_recovery.tsv` |
| Portable panel (`panel.jsonl`) / pedigree arms (`evidence.jsonl`) | `76` people, `5` `12 cM` links, `21` arms | `outputs/panel.jsonl`, `outputs/evidence.jsonl` |
| Unannotated-in-`AADR` supported Mtwapa pairs | `4` (`EA_SW001`, `EA_SW004`, `EA_SW005`) | `outputs/distant_leads.tsv`, `outputs/trios.tsv` |
| Extended `trees.tsv` nodes | `5,721` (`+140` over `26`-panel release) | `outputs/trees.tsv` |

---

## Reproducibility

- Pre-registration: [`DESIGN.md`](DESIGN.md)
- Scripts: [`cohort.py`](cohort.py), [`score.py`](score.py), [`lineages.py`](lineages.py), [`verify.py`](verify.py)
- Offline verification: `python3 17_east_africa/swahili_coast/verify.py`
