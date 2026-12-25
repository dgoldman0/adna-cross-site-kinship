# Study 56 — Viking-Age & Early Medieval Nordic–Baltic Portable Panel (`56_viking_scandinavia`)

![Study 56 Summary](figures/study56_viking_scandinavia.png)

## Overview & Main Takeaways

Study 56 packages the unowned Viking-Age and Early Medieval Nordic, Baltic, and northern European profiles originally screened in Study 1 (`01_viking_age_pilot`, `AADR v66.p1`, `600–1250 CE`) as a standalone `canonical-registry-v1` `main` panel (`viking_scandinavia`, `map_id: grch37_1240k_std`) together with a companion `role: evidence` cross-panel seam layer ([`outputs/seam_evidence_layer.jsonl`](outputs/seam_evidence_layer.jsonl)) linking those individuals back into `medieval_nw_europe`, `carpathian_migration`, and `jewish`.

Starting from the `1,102` rows of Study 1's roster, excluding `12` `SELF_CTRL` technical replicates, `488` `PRIMARY` profiles already owned in `genetic-networks` release `1702f433...` (`294` `medieval_nw_europe`, `157` `carpathian_migration`, `17` `americas`, `8` `jewish,medieval_nw_europe`, `6` `jewish`, `4` `medieval_mediterranean`, `2` `carpathian_migration,jewish`), and `23` sub-`20,000`-SNP profiles (`15,375–19,933` SNPs) yields `579` unowned `PRIMARY >= 20k` candidates across `14` countries (`Denmark 158`, `Sweden 154`, `Poland 96`, `Norway 52`, `Iceland 39`, `Estonia 34`, `United Kingdom 27`, `Russia 8`, `Germany 4`, `Ireland 3`, plus `1` each in `Faroe Islands`, `Italy`, `Lithuania`, and `Ukraine`). Calendar-bound auditing repaired three `AADR v66.p1` `Full Date` typos (`PCA0155.SG` and `PCA0159.SG` written as `850-1050 BCE` despite `1000 BP = 950 CE`; `CGG_2_107019.SG` written as `1300-1100 calBCE` despite `1275±125 BP`).

Four empirical results govern the exported panel and cross-panel seam layer:

1. **Zero cross-panel duplicates across all `28` existing panels and four cross-study Danish re-sequenced skeletons deduplicated:** Screening all `579` candidates against the `8,699`-profile `28`-panel merged bundle (`9,278` total profiles, `prescreen_global.py --uniform-bundle-mask`) returns `0` cross-panel duplicate holds and `4` within-cohort Danish skeleton replicates sequenced independently by *Margaryan et al. Nature 2020* (`Pass`) and *McColl et al. bioRxiv 2025* (`PROVISIONAL_PASS`): `VK362.SG × CGG_2_106782.SG` and `CGG_2_106774.SG × VK292.SG` (Bogøvej), `VK315.SG × CGG_2_106827.SG` (Bakkendrup), and `CGG_2_107518.SG × VK296.SG` (Hundstrup Mose; all `21–22/22` chroms `<= 0.65`, `median 0.540–0.564`, `0` mt/Y discordances). Retaining the highest-SNP representative leaves **`575` unique focal individuals** (`342` `UDG = minus`, `222` unrecorded shotgun `..`, `11` `UDG = half/USER`).
2. **Paired all-SNP (`main`) + strict transversion-only (`tv_only`) screening and within-site baseline auditing:** Across `575` focal individuals plus `213` Northern/Central European anchors (`788` profiles), `29 / 30` cemeteries with `>= 5` focal individuals sit cleanly around `0.997–1.001` on both all-SNP and transversions; the sole depressed site on all-SNP (`Poland:Santok`, `n = 28`, `median = 0.9844`) rebounds to `1.0093` on transversions, reflecting `UDG = minus` transition shift rather than bottleneck compression. All `6` PMDtools damage-restricted (`_d.SG`) profiles—which paired artificially at `r = 0.89–0.95` with each other and with ancient Brazilian `Sumidouro*_d.SG` in the global OOF-SVD scan due to shared reference-mapping bias—produce `0` triggers in `Adaptive Kinship`.
3. **`22` measured `>= 12 cM` within-panel links and `26` pedigree arms across `12` family clusters (`30` individuals):**
   - `15` within-site `Adaptive Kinship` links replicating at `20/20` `main` and `19–20/20` `tv_only` (`both_alleles_excess == 1`): Salme four brothers (`6/6` pairs among `VK483/485/490/497`), Hofstaðir (`3/3` among `VK110/111/230`), Skomsta (`VK517 × VK527`), Varnhem (`VK33 × VK406`), Öland (`VK342 × VK354`), Brimnes (`DAV-A8 × DAV-A9`), Nord-Rollnes (`CGG_2_107017 × CGG_2_107019`), and Kaagården (`CGG_2_106787 × CGG_2_106790_rmContam`).
   - `2` Öland ↔ Skomsta (`335.8 km`) cross-site links (`VK342 × VK517` `20/20` `tv_only` + `101.1 cM` `0/135`-null `4`-way; `VK342 × VK527` `18/18` `tv_only` + `151.0 cM` `0/135`-null `4`-way; Study 1 `C2`/`C3`).
   - `5` Stage-2 `0/135`-null `4`-way `TV` pHMM-validated within-cemetery links whose `r = 0.962–0.978` sat above `Adaptive Kinship`'s strict `0.95` cutoff: Salme `VK490 × VK555` (`chr7` `81.0 cM`, global non-minus peers), Salme `VK497 × VK555` (`chr7` `58.7 cM`, sharing the same `chr7` segment with brother `VK490`), Hofstaðir `VK102 × VK225` (`chr12` `90.1 cM`, Nordic TV peers, `6/6` sub), Salme `VK484 × VK554` (`chr5` `38.4 cM`, `22/22` LOCO), and Salme `VK489 × VK512` (`chr2` `43.5 cM`, `22/22` LOCO).
   - `4` additional within-panel pedigree arms without `>= 12 cM` `4`-way segments: AADR-recorded low-overlap Gerdrup `VK215 × VK216` (`ov = 2,155`, `GK onlyAB_1 +18.0/+4.9`, `22/22` LOCO), Salme brother-relative leads `VK483 × VK555` and `VK485 × VK555` (`22/22` LOCO), and cross-study Bogøvej (`1.1 km`, spelling variant `Bogøvej`/`Bogevej`) lead `CGG_2_106778 × VK288` (`GK onlyAB_3 +36.7/+9.0`, `22/22` LOCO). All other cross-site prescreen checks (`CGG_2_107386 × VK365`, `VDP-A5 × VK127`, `VK458 × vls696`, `VK108 × VK84`, `VK53 × VK99/VK414/VK457`, `CGG_2_017694 × VK475`, `SHK001 × VK518`) remain at `0.0 cM` `4`-way and `0.0 cM` `pedigree_model`.
4. **Cross-panel seam layer (`outputs/seam_evidence_layer.jsonl`) bridging `viking_scandinavia` into existing panels with zero undiscovered long-distance hits outside Study 1:**
   - **`10` measured `>= 12 cM` `grch37_1240k_std` segments across `3` pairs:** `VK144.SG` (`medieval_nw_europe`, Oxford) × `VK279.SG` (Galgedil, `868.5 km`, `20/20` `main`+`tv_only`, `117.1 cM` `0/135`-null `4`-way, Study 1 `K1`); `VK153.SG` × `VK156.SG` (`carpathian_migration`, Bodzia `1.0d`, `20/20` `tv_only`, `155.0 cM` `0/135`-null `4`-way); and `VK20.SG` (`carpathian_migration`, Staraya-Ladoga) × `wes056.SG` (Västerhus, `1,002.4 km`, `8` clean non-MHC `>= 12 cM` `ancIBD` tracts totaling `205.1 cM` from Study 1 `C1` + `kindred-1` Mendelian trio + `22/22` LOCO).
   - **`15` validated arm-only cross-panel kinships (`22/22` LOCO):** `10` AADR-recorded pairs across Bodzia (`VK153 × VK154`), Kurevanikha (`VK160 × VK161`), Rookery Hill (`I14540 × I14541`, `I14540 × I14534`), Worth Matravers (`I11568 × I20637`, `I11569 × I11580`, `I11576 × I11578`), Cambridgeshire (`cambridgeshire942 × 952`, `cambridgeshire934 × 952`), and Shekshovo-9 (`SHE002 × SHE006`); plus `5` unannotated-in-AADR `lead` arms across Ląd (`PCA0186 × PCA0203`), Markowice (`PCA0155 × PCA0156`), Rumin (`PCA0246 × PCA0247`, `PCA0244 × PCA0247`), and Salme (`VK482 × VK555`, arm-only since `VK482.SG` sits in `jewish`).
   - **`1` explicit `hold` arm** for `PCA0333.SG × PCA0386.SG` (Ostrów Lednicki × Santok, Study 1's `~40%` male `chrX` cross-library mixture), preventing accidental linking on future merges. Unresolved `0.09×` shared-lane pairs (`PCA0238 × PCA0244/PCA0246`) and all distant cross-panel checks (`GRK015 × VK51`, `VK273 × VK334`, `GRO019 × VK34`, `SB676 × VK95/VK53`, `SHK001 × SHK002`, `CGG_2_017694 × Kivutkalns19`) are left unpromoted (`0.0 cM` `4`-way).

---

## Stage-2 Validation Summary (`outputs/stage2_audit.tsv`)

| Pair (`Scope`) | Sites / Context | Overlap (`all / TV`) | `4`-Way TV IBD (`0/135`-null) | `GK` Best (`LLR all / TV`, LOCO TV) | Export Disposition |
|---|---|---:|---:|---|---|
| `CGG_2_106787 × CGG_2_106790_rmContam` (`within`) | Kaagården (DK) | `38,960 / 11,217` | `223.5 cM` (`1/1`) | `onlyAB_1` (`+211.2 / +81.4`, `22/22`) | `panel.jsonl` `20/20` link |
| `CGG_2_107017 × CGG_2_107019` (`within`) | Nord-Rollnes (NO) | `490,745 / 123,195` | `121.1 cM` (`2/2`) | `onlyAB_2` (`+205.4 / +149.5`, `22/22`) | `panel.jsonl` `20/20` link |
| `VK342 × VK527` (`within`, `335.8 km`) | Öland ↔ Skomsta (SE) | `510,859 / 124,727` | `151.0 cM`† (`2/2`) | `onlyAB_4` (`+84.3 / +47.8`, `10/22`) | `panel.jsonl` `tv_only 18/18` link |
| `VK342 × VK517` (`within`, `335.8 km`) | Öland ↔ Skomsta (SE) | `503,749 / 122,530` | `101.1 cM` (`2/2`) | `onlyAB_4` (`+42.9 / +29.6`, `22/22`) | `panel.jsonl` `tv_only 20/20` link |
| `VK102 × VK225` (`within`) | Hofstaðir (IS) | `418,620 / 102,114` | `90.1 cM`† (`1/1`) | `onlyAB_4/3` (`+70.1 / +25.7`, `14/22`)† | `panel.jsonl` `4`-way TV link |
| `VK490 × VK555` (`within`) | Salme (EE, AADR `2.5d`) | `431,570 / 104,112` | `81.0 cM` (`1/1`) | `onlyAB_4/3` (`+55.6 / +35.8`, `21/22`) | `panel.jsonl` `4`-way TV link |
| `VK497 × VK555` (`within`) | Salme (EE) | `515,071 / 126,606` | `58.7 cM` (`1/1`) | `onlyAB_4` (`+30.8 / +31.1`, `22/22`) | `panel.jsonl` `4`-way TV link |
| `VK489 × VK512` (`within`) | Salme (EE) | `687,784 / 166,521` | `43.5 cM`† (`1/1`) | `onlyAB_4` (`+18.1 / +19.4`, `22/22`)† | `panel.jsonl` `4`-way TV link |
| `VK484 × VK554` (`within`) | Salme (EE) | `444,682 / 108,801` | `38.4 cM`† (`1/1`) | `onlyAB_4` (`+43.5 / +20.0`, `22/22`)† | `panel.jsonl` `4`-way TV link |
| `VK153 × VK156` (`xpanel`) | Bodzia (`vk × cm`) | `42,500 / 10,809` | `155.0 cM` (`1/1`) | `onlyAB_1` (`+272.6 / +70.1`, `22/22`) | `seam_evidence_layer` `20/20` link |
| `VK144 × VK279` (`xpanel`, `868.5 km`) | Oxford ↔ Galgedil (`mnw × vk`) | `139,559 / 33,190` | `117.1 cM` (`1/1`) | `onlyAB_2` (`+169.7 / +65.9`, `22/22`) | `seam_evidence_layer` `20/20` link |
| `VK20 × wes056` (`xpanel`, `1,002.4 km`) | Ladoga ↔ Västerhus (`cm × vk`) | `398,365 / 97,019` | `0.0` (`205.1 cM` `ancIBD`*) | `onlyAB_4` (`+30.7 / +10.7`, `22/22`) | `seam_evidence_layer` `8` `ancIBD` segs |
| `PCA0333 × PCA0386` (`xpanel`, `135 km`) | Ostrów Lednicki ↔ Santok | `6,992 / 1,713` | `0.0 cM` | `onlyAB_1/2` (`+41.0 / +4.3`, `13/22`) | `seam_evidence_layer` **`hold`** arm |

*†Nordic-peer Stage-2 sensitivity (`viking_bundle`, `--peer-min-ratio 0.96`). \*Study 1 `c1_ibd_tracts.tsv` Mendelian-trio validated diploid tracts. Full `53`-row audit in [`outputs/stage2_audit.tsv`](outputs/stage2_audit.tsv).*

---

## Reproducibility & Offline Verification

All scripts, curated TSVs, portable `panel.jsonl`, `evidence.jsonl`, `seam_evidence_layer.jsonl`, monotonic `trees.tsv` (`5,804 → 6,064`, `+196` YFull 14 + `+64` PhyloTree RSRS 17.2 nodes), and figures are tracked in Git with zero private paths. Verify standalone offline:

```bash
python3 -B 56_viking_scandinavia/verify.py
```

Key files:
- [`DESIGN.md`](DESIGN.md) — Pre-registered cohort boundaries, guardrails, and novelty checks.
- [`prepare_cohort.py`](prepare_cohort.py) — AADR v66.p1 filtering, calendar-bound repair, and metadata enrichment.
- [`run_regional_screen.py`](run_regional_screen.py) — Paired `main` + `tv_only` `Adaptive Kinship` screens and within-site baseline audit.
- [`build_panel.py`](build_panel.py) — Curated table export, portable `panel.jsonl` / `evidence.jsonl` / `seam_evidence_layer.jsonl`, and monotonic `trees.tsv`.
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study56_viking_scandinavia.png`](figures/study56_viking_scandinavia.png) and [`.pdf`](figures/study56_viking_scandinavia.pdf).
- [`verify.py`](verify.py) — Standalone offline integrity, schema, and privacy verifier.
