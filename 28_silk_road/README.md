# Study 28. Common Era Silk Road burials at Dulan and Hetian

**Two Silk Road cemeteries in public `AADR v66.p1` yield distinct, complementary kinship findings under the full two-repository toolkit (`03_adaptive_kinship` and `genetic-network-discovery`).** At **Dulan Wayan Reservoir** (Qinghai, `605–884 calCE`, *Zhu et al. 2022, iScience*), an unannotated male–female pair (**`BB2005.SG × BB2011.SG`**) passes the adaptive screen across all three independent reference panels (`z = 12.36–13.14`, `z_tv = 6.34–6.72`, `ratio = 0.844–0.845`), achieves reproducible 20-seed marker-priority segments on chromosome 11 in both highland reference fits (`19/20` and `12/20`), and is favored as **second-degree kin** across all eight three-person `genetic_kinship.fit_trio` checks (`onlyAB_2`, `LLR = +63.4` to `+168.5` all markers; `+30.9` to `+48.9` transversions). At **Hetian / Khotan** (Xinjiang, `200–400 CE`, *Kumar et al. 2022, Science*), the documented first-degree control **`C390.AG × C402.AG`** triggers genome-wide (`z = 12.18 / z_tv = 5.00`, `onlyAB_1`), while unannotated **`C388.AG × C392.AG`** falls below the automatic `z >= 4.43` / `ratio <= 0.95` floor (`ratio = 0.977/0.974 TV`, `z = 3.20/2.36 TV`) yet aligns with a **fourth-degree kinship candidate** under `pedigree_model` (`154.0 cM` across chromosomes 5 and 8), `genetic_kinship.fit_trio` (`onlyAB_4`, `LLR = +25.6` to `+36.7` on transversions), per-chromosome transversion both-allele checks, and empirical background ranking (`0/26` exceedance in Hetian; `2/276` in Xinjiang).

[Dulan report](dulan/README.md) · [Hetian report](hetian/README.md) · [Pre-registered design](DESIGN.md) · [Reproduction](REPRODUCE.md) · [Input manifest](outputs/inputs.tsv) · [Cross-site summary](outputs/summary.tsv)

## Cross-site summary

| Site | Fit (reference panel) | Focal pairs | Focal triggered | Focal reproducible segments | Documented controls scored | Controls triggered | Controls with reproducible segments |
|---|---|---:|---:|---:|---:|---:|---:|
| [Dulan](dulan/README.md) | `main` (`tibet_qinghai`, `n = 123`) | 45 | **1** (`BB2005 × BB2011`) | **1** (`19/20`, `chr11`) | 24 | 24 | 24 |
| [Dulan](dulan/README.md) | `nepal` (`nepal_himalaya`, `n = 39`) | 45 | **1** (`BB2005 × BB2011`) | **1** (`12/20`, `chr11`) | 5 | 4 | 4 |
| [Dulan](dulan/README.md) | `north_china` (`n = 30`) | 45 | **1** (`BB2005 × BB2011`) | 0 (genome-wide only) | 0 | 0 | 0 |
| [Hetian](hetian/README.md) | `main` (`xinjiang`, `n = 103`) | 28 | **1** (`C390 × C402`, control) | 0 (`1,791` TV sites) | 1 | 1 | 0 |
| [Hetian](hetian/README.md) | `central_asia` (`n = 131`) | 28 | **1** (`C390 × C402`, control) | 0 (`1,812` TV sites) | 7 | 6 | 6 |

No focal × reference cross-site pair triggered the adaptive screen in any of the five fits (`0` cross-site triggers across all 162 Dulan references and 218 Hetian references).

## Registry & lineage comparison (`genetic-networks/current`, 837 historical people)

Comparing all 10 Dulan and 8 Hetian uniparental lineages and calibrated burial ranges against the pinned 837-person `genetic-networks/current` release using `genetic-network-discovery` (pinned YFull 14 and PhyloTree RSRS 17.2 trees) returned:
- **Dulan (`10` focal):** `50` compatible lineage pairs (`34` within `180` years of possible birth, `2` exact within `180` years: `BB2004.SG` basal `mt = D4` matching Austrian Early Medieval Avar burials `LEO020.AG` and `LEO139.AG` carrying `D4+195`).
- **Hetian (`8` focal):** `531` compatible lineage pairs (`189` within `180` years, `7` exact within `180` years: `C389.AG` `U5b1b`, `C393.AG` `T1a1`, and `C401.AG` `U4a2` matching Late Antique / Early Medieval European and Avar comparators bundled in the `jewish` study panel—none touching medieval Jewish burials).

## Portable panel policy

Following [`DESIGN.md`](DESIGN.md):
- **Dulan** exports a validated standalone portable panel [`dulan/outputs/panel.jsonl`](dulan/outputs/panel.jsonl) (`10` people, `1` link: `BB2005.SG × BB2011.SG`, digest `f2b18cf8725b7e558a17fd88b93b830a3101ede8253e9b851a2a5c98ef8c0992`) and companion [`dulan/outputs/evidence.jsonl`](dulan/outputs/evidence.jsonl).
- **Hetian** does not emit an automatic portable link: `C390 × C402` has too few shared transversions (`1,791`) to build a 12 cM transversion-replicated segment, and `C388 × C392` sits below the automatic `z >= 4.43` / `ratio <= 0.95` threshold and uses non-UDG single-stranded (`ss.minus`) libraries requiring raw-read or diploid-imputation follow-up.
- The merged `genetic-networks/current` registry remains unchanged by this study.

## Future Silk Road extensions under `28_silk_road/`

During the Hetian Xinjiang background check ([`hetian/outputs/background_comparison.tsv`](hetian/outputs/background_comparison.tsv)), two pairs among the 95 `KumarFuScience2022` Xinjiang reference genomes—which carry no AADR v66.p1 col-31 `Family relations` labels—exhibited extensive transversion-replicated sharing (`C4132 × C4127`: `1,587.5 cM` all / `1,305.0 cM` TV at `cost = 6`; `C830 × C833`: `711.0 cM` all / `534.5 cM` TV at `cost = 6`). A dedicated Xinjiang sub-study under `28_silk_road/` can screen those sites alongside Xingfulindai, Kara-Djigach, and Chaocheng once controlled-access alignments open.
