# Study 46 — Full 19-Panel Cross-Panel Network Scan (`46_network_sweep`)

**Main result.** Across the expanded `19`-panel `genetic-networks` release (`cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a`, `6,088` distinct historical profiles, `5,898` in `AADR v66.p1` `2M` = `17,390,253` pairwise comparisons), the cross-panel scan flags **zero unannotated cross-panel duplicate skeletons**, recovers **`2,003 / 2,085`** scorable built-in within-panel links inside the same out-of-fold rank-`25` SVD screen (`median z = 28.27`), automatically stitches **`179` within-cemetery split-panel seam pairs** plus **`1` Vienna Basin cross-site split-panel Avar pair** (`CSK032 × MGS292`, `15.8 km`), rejects all **`16`** non-seam European and North African cross-site leads (including `Norwich × Loulé` and `La Monédière × Vasseny`) plus all **`6/6`** AADR-scorable exact dual-lineage (`Y + mt`) pairs as unrelated (`0.0 cM` 4-way), and uncovers **two cross-border, cross-panel, cross-publication Iron Age Eurasian Steppe biological kinship bridges** unannotated in `AADR v66.p1`:

1. **Karaganda Tasmola clan (`iron_age_kazakhstan`, *Gnecchi-Ruscone et al. Sci Adv 2021*) × Eminhuojierte (`xinjiang`, *Kumar et al. Science 2022*), `713–735 km` across the Kazakhstan–China border, exact `Y = R-YP1548`, `728–541 calBCE`:** `C4255.AG.SG` (`Eminhuojierte`, `728–406 calBCE`) shares localized `15.5–57.5 cM` autosomal IBD1 tracts with **three connected members of the Karaganda elite clan `KZ_C01`**: `AKB001.AG` (`Akbeit-1`, `735.4 km`; `25.1 cM` 4-way on `chr10:40.0–65.1 cM`, `5/6` substitution classes balanced, plus `chr8` and `chr11`, `GK onlyAB_4 +25.8 / +15.6 LL`, `22/22` LOCO), its first-degree relative `NUR002.AG` (`Nurken-2`, `715.1 km`; matching the same `chr10`, `chr8`, and `chr11` intervals plus `chr6:139.0–162.0 cM`, `GK onlyAB_4 +28.5 / +8.3 LL`, `22/22` LOCO), and second-degree kinsman `KSH001.AG` (`Karashoky-1`, `713.3 km`; `chr6:71.0–99.5 cM` and `chr1:189.0–246.5 cM`, with the transversion unordered trio `{AKB001, C4255, KSH001}` favoring `AKB001:branches_3_2` by `+6.73 LL` over every single-pair model). Every validated tract beats all `135 / 135` (`0/135`) unrelated nearest-ancestry null intervals on both all SNPs and transversions, whereas `KSH001`'s brother `KSH003.AG` (same `Y = R-YP1548` and Tasmola ancestry) shows near-baseline sharing on `chr10:40.0–72.2 cM` (`r_all = 0.9097`, `0` zero-null tracts overall) and four unrelated `R-YP1548` Kazakhstan burials (`BKT001`, `DA13`, `DA15`, `ESZ001`) sit at background (`r = 0.990–0.993`).
2. **Chaganguole (`xinjiang`, *Kumar et al. Science 2022*) × Tsagaan-Uul Pazyryk (`xiongnu_mongolia`, *Wang et al. Nature 2021*), `302.4 km` across the Altai Mountains, exact `mt = H5a1`, `358–170 calBCE`:** `C2042.AG` (`Chaganguole`, `360–103 calBCE`) and `I6263.AG` (`Tsagaan-Uul`, `358–170 calBCE`) yield `GK onlyAB_4 +55.5 LL` (all) and `+25.5 LL` (transversions) with `22/22` LOCO stability under `30` nearest-ancestry peers (`genome median ratio = 1.0048`; replicated at `+49.3 / +26.5 LL` under a purely Steppe/Altai 30-peer pool) and share **seven `20.5–56.0 cM` autosomal tracts** (`chr1` ×2, `chr4`, `chr8`, `chr9`, `chr17`, `chr19`; `251.5 cM` all / `88.5 cM` transversions), all seven beating `135 / 135` unrelated nearest-ancestry null intervals on both all SNPs and transversions.

Because raw alignments for `C4255.AG.SG` and `C2042.AG` reside under controlled access at GSA-Human (`PRJCA005576`) rather than ENA or AWS S3, both cross-border Steppe bridges are documented here as pseudo-haploid multi-chromosome discoveries rather than Stage 3 diploid-imputed registry edges.

![Study 46 summary figure](figures/study46_network_sweep.png)

---

## 1. Release Growth & 19-Panel Uniparental Sweep (Part A)

Since the five-panel cross-sweep in Study 27 (`837` historical people), regional panel construction and Study 43's BAM-recovered `PRJEB53564` mtDNA integration have expanded the merged `genetic-networks` collection `7.3×` (`outputs/graph_summary.tsv`, `outputs/registry_inputs.tsv`):

| Metric | Study 27 (`5` panels) | Study 46 (`19` panels, `cd1cc150...`) |
|---|---:|---:|
| Distinct historical profiles (`historical roots`) | 837 (`763`) | **6,088** (`5,770`) |
| Measured linked pairs (`intervals`) | — | **2,120** (`4,700`) |
| Connected measured components (`largest`) | — | **305** (`269`) |
| Reviewed identity holds | — | **29** |
| Projected reference placements (`Y` / `mt`) | — | **5,590** (`2,101` / `3,489`, incl. `107` Study 43 BAM-recovered) |
| Cross-panel `<= 180 yr` exact matches (`Y` / `mt`) | — | **4,843** (`1,581` / `3,262`; `465` using Study 43 BAM mtDNA) |
| Cross-panel `<= 180 yr` nested matches (`Y` / `mt`) | — | **73,031** (`37,268` / `35,763`) |
| Cross-panel `<= 180 yr` exact dual-lineage (`Y + mt`) | — | **7** pairs (`841` any dual-lineage) |

The densest exact `<= 180 yr` uniparental cross-panel frontiers (`outputs/lineage_panel_counts.tsv`) connect `carpathian_migration × medieval_nw_europe` (`688` exact: `391` Y, `297` mt), `iron_age_nw_europe × punic_greek_med` (`530` exact: `200` Y, `330` mt), and `carpathian_migration` against `roman_balkans`, `roman_iberia`, and `roman_italy` (`1,020` combined exact matches).

Reconciling live autosomal out-of-fold scores onto all `4,112 / 4,843` AADR-scorable exact `<= 180 yr` cross-panel lineage matches (`outputs/lineage_exact_180yr.tsv`) separates deep shared ancestry from recent kinship: `4,108 / 4,112` sit at unrelated background (including all `6 / 6` AADR-scorable exact `Y + mt` pairs, with `z_all = -0.80 .. +1.64` and `0.0 cM` 4-way), while the **only four** matches passing the pre-registered lineage-prioritized autosomal gate (`r <= 0.975, z >= 3.5, z_tv >= 2.0`) are the Oylum Höyük `1000 CE` seam mother–daughter pair (`I14790.AG × I14791.AG`, `mt = N3a`) and the three primary Iron Age Steppe edges (`AKB001 × C4255`, `NUR002 × C4255`, `C2042 × I6263`).

---

## 2. Full `17.39M`-Pair Autosomal Duplicate Audit, Control Calibration & Seam Bridges (Part B)

A single exact 22-chromosome GEMM pass over all `5,898` AADR `2M` profiles (`1,229,976` autosomal SNPs; `outputs/aadr_inputs.tsv`) followed by a three-fold ($c \bmod 3$) out-of-fold rank-`25` symmetric SVD population-structure model (`outputs/control_calibration.tsv`) established three global baselines:

1. **Zero cross-panel duplicate skeletons (`outputs/cross_panel_identity.tsv`):** Across all `17,390,253` pairs (all dates, all `19` panels), zero disjoint cross-panel pairs met the `>= 20/22` autosome duplicate-skeleton hold criteria (`max <= 0.65` or `mean <= 0.58` with `>= 20/22 <= 0.65`), indicating that panel ownership deduplication and prior regional identity holds have left no hidden cross-panel re-sequenced skeletons in the release.
2. **Empirical within-panel control calibration:** The out-of-fold rank-`25` SVD screen centered unrelated cross-panel $z$-scores near zero (`all: med = -0.021, MAD scale = 0.900`; `tv: med = -0.015, MAD scale = 0.787`) and recovered **`2,003 / 2,085`** scorable built-in `merged.jsonl` links at the primary trigger (`r <= 0.960, z >= 5.0, z_tv >= 2.5`; **`2,016 / 2,085`** at `r <= 0.970, z >= 4.0, z_tv >= 2.0`; control median `z = 28.27`).
3. **`179` split-cemetery within-site seam bridges (`outputs/cross_panel_triggers.tsv`, `outputs/cross_site_and_seam_audit.tsv`):** Of `187` primary cross-panel triggers, `179` connect close relatives buried at the same cemetery (`km = 0.0`) whose ownership spans two panels:
   - `169` `carpathian_migration × jewish` Avar pairs (`Mödling`, `Leobersdorf`, `Kunpeszér`, `Kunszállás`, `Tiszagyenda`, `Obersiebenbrunn`), split because `29` burials carrying `jewish` arms stayed owned by `jewish`;
   - `7` `iron_age_nw_europe × jewish` Dorset Iron Age pairs at `Winterbourne Kingston` (`WBK40/WBK105 × WBK14/17/34/42`, `116.9–1,744.9 cM` 4-way, `GK onlyAB_2` to `onlyAB_4`);
   - `2` `punic_greek_med × roman_italy` Etruscan pairs across the `201/200 BCE` Tarquinia seam (`TAQ005.AG × TAQ015.AG`, `3,314.9 cM` 4-way, `GK onlyAB_1 +973.0 / +592.5 LL`; `TAQ015.AG × TAQ018.AG`, `1,250.7 cM` 4-way, `GK onlyAB_2 +368.5 / +218.7 LL`, both `22/22` LOCO and `6/6` substitution classes balanced);
   - `1` `roman_anatolia × medieval_mediterranean` Byzantine pair across the `1000 CE` Oylum Höyük seam (`I14790.AG × I14791.AG`, `2,589.6 cM` 4-way, `GK onlyAB_1 +721.1 / +440.2 LL`, `22/22` LOCO, `6/6` substitution classes balanced).

---

## 3. Relaxed Contemporary Cross-Site Sweep & Nearest-Ancestry Validation

Because the two lineage-nominated Steppe bridges sat just above `r = 0.960` (`0.965–0.970`), `relaxed_cross_site_scan.py` fixed calendar-range parsing for the `74` contextual `jewish` arms lacking `birth` records in `context/merged/pedigrees.jsonl` and swept the entire contemporary (`min_birth_gap <= 250 yr`) cross-site (`km >= 10 km`) cross-panel window down to `r <= 0.980, z_all >= 5.0, z_tv >= 2.5` (`outputs/relaxed_cross_site_leads.tsv`). Across all `17.39M` pairs, only **`20`** cross-panel contemporary cross-site pairs entered this window:

- **`16 / 20` collapsed to `0.0 cM` 4-way under `30` nearest-ancestry unrelated high-coverage peers** (`nearest30_genome_med_ratio = 0.93–1.24`, `pm_tv_c6 = 0.0 cM` for all `16`), driven by residual shared ancestry outside the 25-axis global SVD: West-African/Maghrebi-admixed medieval and classical pairs (`LP115_5 × gun011`, `EAS003 × LP115_5`, `EAS003 × gun011`, `I18193/R11759/I24205 × I22113/I22001/R10770`), `Norwich SB676 × Loulé LP115_7` (`1,868 km`, `GK +2.7 / +2.5`), `Norwich SB676 × I11094` / `ST1633`, `La Monédière BES1154 × Vasseny VAS79-2` (`665 km`), and `DA27_d × DA26 / DA39`.
- **`1 / 20` recovered a known Vienna Basin Avar split-panel cross-site link:** `CSK032.AG` (`Csokorgasse`, Vienna, `carpathian_migration`) × `MGS292.AG` (`Mödling`, `jewish`, `15.75 km`, both *Wang et al. Nature 2025*; `80.86 cM` 4-way across `chr7` and `chr17`, `GK onlyAB_4 +50.3 / +15.9 LL`, `22/22` LOCO, `11` zero-null tracts, `nearest30_genome_med = 1.0158`). `CSK032.AG` already links to `MGS007`, `MGS260`, and `MGS331` inside `carpathian_migration`.
- **`3 / 20` comprised the primary edges of the two Iron Age Steppe bridges**, evaluated alongside Karashoky-1 clan members `KSH001.AG` and `KSH003.AG` in `outputs/nearest_ancestry_validation.tsv` and `outputs/nearest_ancestry_tracts.tsv`:

| Pair (`panels`) | Distance (`km`) | Dates (`lineage`) | OOF `r` (`z_all / z_tv`) | Nearest-30 genome med | `4-way` cM (`sub`) | `pm` all / TV (cM) | `GK` best (`LLR all / TV`) | LOCO (`all / TV`) | `0/135`-null tracts |
|---|---:|---|---|---:|---|---:|---|---:|---:|
| `AKB001.AG × C4255.AG.SG` (`kz × xj`) | 735.4 | 826–547 × 728–406 BCE (`Y=R-YP1548`) | 0.9697 (`9.20 / 4.51`) | 1.0088 | `25.1` (`5/6`) | 56.5 / 56.0 | `onlyAB_4` (`+25.8 / +15.6`) | 22 / 22 | **3** (`chr10,8,11`) |
| `NUR002.AG × C4255.AG.SG` (`kz × xj`) | 715.1 | 778–541 × 728–406 BCE (`Y=R-YP1548`) | 0.9688 (`8.32 / 3.41`) | 1.0073 | `0.0` (`-`) | 165.5 / 29.0 | `onlyAB_4` (`+28.5 / +8.3`) | 22 / 22 | **5** (`chr10,8,11,6,2`) |
| `KSH001.AG × C4255.AG.SG` (`kz × xj`) | 713.3 | 781–544 × 728–406 BCE (`clan 2.0d`) | 0.9793 (`6.14 / 2.04`) | 1.0280 | `0.0` (`-`) | 152.5 / 43.5 | `onlyAB_4` (`+18.3 / +1.3`) | 22 / 19 | **4** (`chr6,1,7,14`) |
| `KSH003.AG × C4255.AG.SG` (`neg ctrl`) | 713.3 | 700–500 × 728–406 BCE (`Y=R-YP1548`) | 0.9772 (`6.25 / 1.91`) | 1.0138 | `0.0` (`-`) | 55.0 / 23.0 | `onlyAB_4` (`+3.5 / +1.1`) | 22 / 20 | **0** (`chr10 r=0.91`) |
| `C2042.AG × I6263.AG` (`xj × mn`) | 302.4 | 360–103 × 358–170 BCE (`mt=H5a1`) | 0.9648 (`10.45 / 3.66`) | 1.0048 | `0.0` (`-`) | 251.5 / 88.5 | `onlyAB_4` (`+55.5 / +25.5`) | 22 / 22 | **7** (`chr1×2,4,8,9,17,19`) |

### Methodological & Historical Notes on the Two Steppe Bridges

- **Shared-locus Mendelian transmission across `KZ_C01 × C4255.AG.SG`:** Back in Study 15B (`15_eurasian_steppe/iron_age_kazakhstan`), uniparental matching had already noted that the Karaganda Tasmola elite clan `KZ_C01` (`Akbeit-1`, `Nurken-2`, `Karashoky-1`) shared `Y = R-YP1548` with `C4255.AG.SG` in northern Xinjiang. Autosomal scoring now shows that `AKB001.AG` and `NUR002.AG` (`1.0d` relatives `34.6 km` apart) inherit the **same localized segments** with `C4255.AG.SG` on `chr10:40–65 cM` (`r_all = 0.56–0.64`, `r_tv = 0.51–0.59`, `0/135` null), `chr8:51–70 cM` (`r_all = 0.68`, `r_tv = 0.58–0.67`, `0/135` null), and `chr11:10–51 cM` (`r_all = 0.78–0.79`, `r_tv = 0.77–0.81`, `0/135` null). `NUR002` additionally shares `chr6:139–162 cM` (`r_tv = 0.65`, `5/6` sub, `0/135` null), `KSH001` shares `chr6:71–100 cM` (`r_tv = 0.73`, `5/6` sub, `0/135` null) and `chr1:189–247 cM` (`0/135` null), and `KSH003` serves as an internal Mendelian recombination contrast on `chr10` (`r_all = 0.9097`). In the unordered nearest-30 trio `{AKB001, C4255, KSH001}` (`outputs/steppe_nearest_trios.tsv`), transversions favor `AKB001.AG:branches_3_2` (`268.38 LL`) by `+6.73 LL` over any single-pair model (`onlyAC_2 = 261.66 LL`), consistent with `C4255.AG.SG` connecting patrilineally to the Karaganda Tasmola clan at roughly fourth-to-fifth degree across the Tarbagatai / Dzungarian corridor.
- **Why `C2042.AG × I6263.AG` registers `0.0 cM` in the strict 4-way Viterbi intersection despite seven `0/135`-null tracts:** Under both the 25D SVD nearest-30 peer pool (`genome med = 1.0048`) and a purely Steppe/Altai 30-peer pool (`xinjiang + xiongnu_mongolia + iron_age_kazakhstan`, `GK +49.3 / +26.5 LL`, `pm = 222.5 / 81.0 cM`), all seven `20.5–56.0 cM` tracts sit right near the theoretical `0.75` pseudo-haploid IBD1 expectation (`r_all = 0.67–0.81`, `r_tv = 0.61–0.80`, every tract `0/135` below both `30` `endpoint × peer` and `105` `peer × peer` unrelated intervals). The standalone 4-way Viterbi caller requires all four thinned forward/reverse all/TV passes to drop simultaneously below `~0.68`, which `AKB001 × C4255` clears on `chr10` (`0.59–0.64`) while `C2042 × I6263`'s `~0.75` IBD1 blocks are integrated instead by `pedigree_model` (`all_c10`, `tv_c6`) and `Genetic Kinship` (`+55.5 / +25.5 LL`, `22/22` LOCO).
- **Archive & novelty caveat:** Neither pair carries a `Family relations` entry in `AADR v66.p1`, nor were cross-publication kinships between *Gnecchi-Ruscone et al. 2021*, *Kumar et al. 2022*, and *Wang et al. 2021* reported in the source cohorts. Because `C4255.AG.SG` and `C2042.AG` raw alignments sit under controlled GSA-Human access (`PRJCA005576`), diploid `GLIMPSE2 + ancIBD` phasing is not currently runnable from public ENA/AWS S3 mirrors; exact generational degree remains approximate (`~4th–5th` degree) pending diploid phasing or a joint Steppe multi-panel release.

---

## 4. Reproducibility & Verification

All outputs are version-controlled under `outputs/` with SHA-256 provenance manifests (`outputs/registry_inputs.tsv`, `outputs/aadr_inputs.tsv`):

```bash
python3 -B 46_network_sweep/verify.py --registry ../genetic-networks
```

Scripts (pass archive/registry paths via CLI flags; no hardcoded workspace paths):
- [`sweep_lineages.py`](sweep_lineages.py) — Part A 19-panel uniparental & graph sweep.
- [`scan_autosomal.py`](scan_autosomal.py) — Part B full `17.39M`-pair 22-autosome duplicate audit and out-of-fold rank-`25` SVD screen.
- [`audit_cross_site.py`](audit_cross_site.py) — Uncapped Stage-2 audit of cross-site triggers, dual-exact lineage pairs, and non-Carpathian seams.
- [`relaxed_cross_site_scan.py`](relaxed_cross_site_scan.py) — Relaxed `r <= 0.980` contemporary cross-site sweep, 30-peer nearest-ancestry validation, 15-peer (`135`-interval) segment null tests, and Tasmola × Eminhuojierte unordered trios.
- [`make_figure.py`](make_figure.py) — Rebuilds [`figures/study46_network_sweep.png`](figures/study46_network_sweep.png) and [`.pdf`](figures/study46_network_sweep.pdf).
- [`verify.py`](verify.py) — Standalone regression and provenance verifier.
