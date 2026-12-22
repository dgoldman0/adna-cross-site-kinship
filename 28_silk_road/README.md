# Study 28. Common Era and Iron/Bronze Age Silk Road burials (`28_silk_road/`)

**Three Silk Road sub-studies in public `AADR v66.p1` yield complementary kinship, pedigree, and methodological results under the full two-repository toolkit (`03_adaptive_kinship` and `genetic-network-discovery`).** At [**Dulan Wayan Reservoir**](dulan/README.md) (Qinghai, `605–884 calCE`, *Zhu et al. 2022, iScience*), unannotated **`BB2005.SG × BB2011.SG`** passes the adaptive screen across all three reference panels (`z = 12.36–13.14`, `z_tv = 6.34–6.72`), retains a chromosome 11 interval in the original draws for both highland fits (`19/20` and `12/20`), and favors **second-degree kinship (`onlyAB_2`) across 22 of 22 LOCO chromosome omissions on both all markers and transversions**. At [**Hetian / Khotan**](hetian/README.md) (Xinjiang, `200–400 CE`, *Kumar et al. 2022, Science*), recorded first-degree control **`C390.AG × C402.AG`** triggers genome-wide (`onlyAB_1`), while unannotated **`C388.AG × C392.AG`** sits above the automatic `ratio <= 0.95` gate yet persists as a **multi-chromosome ~fourth-degree kinship candidate (`onlyAB_4`) across ancestry-matched Xinjiang peers (`xinjiang_matched40`), 22 of 22 LOCO omissions (all and TV), six-class `ss.minus` substitution checks, and un-gated forward/reverse Stage-2 pHMM scans (`~90 cM` on chromosome 5 plus chromosomes 8 and 14)**. Expanding to the [**full 153-person, 38-site Xinjiang cohort**](xinjiang/README.md) (*Kumar et al. 2022*), the screen recovers both AADR controls (`2/2`) and `15` within-site reproducible-segment pairs across `10` cemeteries—including two resolved three-person Iron Age families at Zhagunluke (Zaghunluq)—while era-stratified checks weigh against recent cross-site kinship for all three cross-site genome-wide leads.

[Substudy 28A: Dulan](dulan/README.md) · [Substudy 28B: Hetian](hetian/README.md) · [Substudy 28C: Xinjiang (`n = 153`)](xinjiang/README.md) · [Pre-registered design (28A–B)](DESIGN.md) · [Pre-registered design (28C)](xinjiang/DESIGN.md) · [Reproduction](REPRODUCE.md) · [Input manifest](outputs/inputs.tsv) · [28A–B summary](outputs/summary.tsv) · [28C summary](xinjiang/outputs/summary.tsv)

The [unordered trio and distant-kin review](../03_adaptive_kinship/followup/README.md) retained the original middle person for all four Xinjiang trios. Seven of 14 additional pairs shared a stretch of at least 12 centimorgans across both marker sets, directions and reference panels. These include two Wutulan comparisons involving C1647. At Hetian the sharing on chromosome 5 persisted, while fourth and fifth degree fit nearly equally well in the wider panel. The original panels and counts below remain unchanged.

## Summary across sub-studies

| Sub-study | Fit (reference panel) | Cohort / focal pairs | Triggered | Reproducible segments (`>= 11/20`) | Documented AADR controls recovered | Key outcome |
|---|---|---:|---:|---:|---:|---|
| [28A. Dulan](dulan/README.md) | `main` (`tibet_qinghai`, `n = 123`) | 45 | **1** (`BB2005 × BB2011`) | **1** (`19/20`, `chr11`) | **24 / 24** | Unannotated 2nd-degree (`22/22` LOCO all & TV); exported `panel.jsonl` |
| [28A. Dulan](dulan/README.md) | `nepal` (`nepal_himalaya`, `n = 39`) | 45 | **1** (`BB2005 × BB2011`) | **1** (`12/20`, `chr11`) | **4 / 5** | Replicates `chr11` & `onlyAB_2` (`+174.3 / +44.3` TV) |
| [28A. Dulan](dulan/README.md) | `north_china` (`n = 30`) | 45 | **1** (`BB2005 × BB2011`) | 0 (genome-wide only) | — | Under-matched lowland ref (`n = 20`) ties `onlyAB_1`/`2` |
| [28B. Hetian](hetian/README.md) | `main` (`xinjiang`, `n = 103`) | 28 | **1** (`C390 × C402`, control) | 0 (`1,791` TV sites) | **1 / 1** | Unannotated `C388 × C392` ~4th-degree candidate (`22/22` LOCO `matched40`, `~90 cM` un-gated `chr5` all & TV) |
| [28B. Hetian](hetian/README.md) | `central_asia` (`n = 131`) | 28 | **1** (`C390 × C402`, control) | 0 (`1,812` TV sites) | **6 / 7** (`6/6` triggered repro) | Replicates `C390 × C402` and `C388 × C392` (`chr5`/`chr8`/`chr14`) |
| [28C. Xinjiang](xinjiang/README.md) | `main` (`all_xinjiang`, `n = 153`) | `11,306` | **19** (`17` within, `2` cross) | **15** (`12/20–20/20` fwd=rev) | **2 / 2** | `15` within-site pairs across `10` cemeteries (`2` Zhagunluke trios: `XJ_C10`, `XJ_C15`); `panel.jsonl` (`13` links) |
| [28C. Xinjiang](xinjiang/README.md) | `ia_hist` (`BP <= 2800`, `n = 126`) | `7,654` | **16** (`15` within, `1` cross) | **14** | **1 / 1** | Replicates Iron Age/Historical within-site families |
| [28C. Xinjiang](xinjiang/README.md) | `bronze_age` (`BP > 2800`, `n = 27`) | `344` | **2** (`2` within, `0` cross) | **1** (`C1699 × C1703`) | **1 / 1** | Cross-site `C1701 × C3349` collapses (`joint = 0`, `0 cM` on `ba_only`) |

No focal × reference cross-site pair triggered in Dulan or Hetian (`0` cross-site triggers), and all three cross-site genome-wide leads inside the full Xinjiang screen (`C2032 × C2043`, `C1235 × C1633`, `C1701 × C3349`) lacked localized IBD support once checked against chronological gaps and era-matched references ([`xinjiang/outputs/targeted_audit.tsv`](xinjiang/outputs/targeted_audit.tsv)).

## Lineage comparisons with the archived five-panel and seven-panel releases

Comparing uniparental lineages and calibrated burial ranges against the pinned 837-person archived registry release (`YFull 14` + `PhyloTree RSRS 17.2`):
- **Dulan (`10` focal):** `50` compatible lineage pairs (`33` within `180` years; `2` exact within `180` years: `BB2004.SG` basal `mt = D4` vs. Austrian Avar comparators `LEO020.AG` and `LEO139.AG`).
- **Hetian (8 people).** Five of 531 compatible lineage matches shared the same label and fell within 180 years of possible birth. Overall, 184 met the date criterion. The exact matches include C387 at Hetian and DA143 at Nesvetay-4, both assigned mitochondrial U4b1a4.
- **Xinjiang family clusters (`34` members across `15` clusters):** `1,003` compatible lineage pairs (`304` within `180` years; `4` exact within `180` years: `C1197.AG` `A+152+16362` vs. `DA136.SG`/`SGZ002.AG`, `C1699.AG` `H2a1` vs. Bronze Age Dinkha Tepe `I4236.AG`, and `C3671.AG.SG` `H2b` vs. `I16644.AG`; plus `C1220.AG` `Y = Q-YP4000` ancestral to `SHD001.AG`). None of the three sub-studies matched medieval Jewish burials.
- **Seven archived panels (1,000 people).** Among 2,429 compatible comparisons involving a Silk Road burial, 692 fell within 180 years of possible birth and 25 of these shared an exact label. The [107 selected pairs](outputs/cross_panel_targets.tsv) include those 25, Y matches at tree depth 27 or deeper with overlapping birth ranges, and all 14 Dulan–Xinjiang pairs within 180 years.

The [genome-wide comparison](outputs/cross_panel_lineage_scores.tsv) gave little support for recent kinship across those panels. The highest log likelihood ratio was 2.27 across all markers and 3.35 on transversions. Both marker sets favored unrelated for C387 and DA143 and for C1650 in Xinjiang and I10944 at Himera, Sicily, who share the paternal label N-Y147969. The latter pair had a 26 cM total in the more permissive transversion scan and zero in the all-marker scan. All pairs used the same [60 Xinjiang references](outputs/cross_panel_references.tsv). Reference composition and marker coverage limit the inference.

The correction uses [reviewed birth bounds or explicit burial dates](outputs/registry_dates.tsv). Earlier selections approximated missing birth records with a window around the mean. Five pairs entered and one left the seven-panel target list. The 107 scores replace the original 103 as a set because the reference selection excludes all targets. For C387 (200–400 CE) and DA143 (800 BCE–100 CE), the two possible birth ranges meet only at 100 CE given ages of 0–100 years.

## Repeating marker selection from both chromosome ends

[Study 29](../29_regional_followup/README.md) reproduced the original draws and tested whether both directions supported the same 12-centimorgan window. The Dulan main fit passed on chromosome 11. With Nepal references the vote count fell from 12 of 20 from the left to 9 of 20 from the right. In Xinjiang, 14 of the 15 original main comparisons retained a common window. For C1197 and C1203 the strongest windows fell on chromosomes 7 and 5 respectively. Both remain in the genome-wide results.

## Portable panel policy

Following [`DESIGN.md`](DESIGN.md) and [`xinjiang/DESIGN.md`](xinjiang/DESIGN.md):
- **Dulan (`28A`):** Standalone validated [`dulan/outputs/panel.jsonl`](dulan/outputs/panel.jsonl) (`10` people, `1` link: `BB2005.SG × BB2011.SG`, digest `fa0e710d05099731a9f939f69170bb937641d48795b2b88d46f6523fea1c642e`) and [`dulan/outputs/evidence.jsonl`](dulan/outputs/evidence.jsonl).
- **Hetian (`28B`):** No automatic `panel.jsonl` link emitted (`C390 × C402` has `1,791` shared transversions; `C388 × C392` sits above the `ratio <= 0.95` gate and uses `ss.minus` libraries whose alignments are controlled access).
- **Xinjiang (`28C`):** Standalone validated [`xinjiang/outputs/panel.jsonl`](xinjiang/outputs/panel.jsonl) (`153` people, `13` qualifying within-site reproducible-segment links, digest `3db565058290aca6d2ad44e901836960e8f2d8cc0ce53d3c56fa78df37ba7d66`) and [`xinjiang/outputs/evidence.jsonl`](xinjiang/outputs/evidence.jsonl).
- The merged `genetic-networks/current` registry remains unchanged by this study.

## Future Silk Road extensions under `28_silk_road/`

Additional Silk Road sites whose sequencing alignments currently remain under controlled access (Xingfulindai, Kara-Djigach, Chaocheng, and raw Xinjiang `PRJCA005576` BAMs for diploid imputation of `C388 × C392` and `XJ_C15`) can be appended as dedicated sub-studies once public alignments become available.
