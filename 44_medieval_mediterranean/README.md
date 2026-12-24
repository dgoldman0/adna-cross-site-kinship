# Study 44: High and Late Medieval Mediterranean Kinship Network (`1001–1850 CE`)

**Pre-registration:** [`DESIGN.md`](DESIGN.md) · **Offline verifier:** [`verify.py`](verify.py)

This study closes the post-`1000 CE` Mediterranean gap left by the four Roman and Late Antique panels (`roman_iberia`, `roman_italy`, `roman_balkans`, `roman_anatolia`). Screening **`170` focal burials** (`1001–1850 CE`, `>= 50,000` autosomal 1240k SNPs in public `AADR v66.p1`, `13` countries, `127` `Pass` + `43` `PROVISIONAL_PASS`, excluding the Atlantic Canary Islands and all modern reference cohorts) alongside **`118` read-only seam anchors** (`750–1000 CE` Mediterranean + `14` post-`1000 CE` already-owned profiles) and **`56` earlier Roman Mediterranean background peers** (`344` genomes, `58,947` scored pairs in `main`) recovers **`8 / 8` focal archive controls**, **`1 / 1` cross-boundary `1000 CE` seam control** (Oylum Höyük mother–daughter `I14790.AG × I14791.AG`), **`3` unannotated-in-AADR reproducible `>= 12 cM` Portuguese kinships** (resolving the `São Miguel de Odrinhas` three-person kindred uniquely to `LP114_3:separate_1_3`), a **four-person two-publication Ottoman village kindred at Barç, Albania**, and one additional distant-kinship pair at Byzantine `Stratonikeia-West-Church`, with **zero validated cross-site links** and **zero duplicate-skeleton identity holds**.

![Study 44 High and Late Medieval Mediterranean Summary](figures/study44_medieval_mediterranean.png)

## 1. Cohort Composition, Controls & Identity Safeguards

All genotypes come read-only from public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`; SHA-256 digests in [`outputs/inputs.tsv`](outputs/inputs.tsv)):

- **Focal roster (`170` burials, [`outputs/people.tsv`](outputs/people.tsv)):** Portugal (`43`, `Roca-Rada et al. Genome Biol 2025`, `PROVISIONAL_PASS`, `ds.half` Twist1.4M), Italy (`37`), Turkey (`36`), Spain (`19`), Albania (`11`), Lebanon (`9`, Crusader Sidon `Haber 2019`), Croatia (`4`), Montenegro (`3`), Serbia (`3`), Israel (`2`), North Macedonia (`1`), Greece (`1`), and Syria (`1`). One focal Turkish burial (`I20571.AG`, `Çapalıbağ`, `1486 CE`) is an arm-free comparator in `jewish.jsonl`; all other `169` individuals are absent from the live `17`-panel release (`073ec56a...`). One burial carries aneuploid sex annotation `U (XXY)` and maps conservatively to `?` in `evidence.jsonl`.
- **22-autosome duplicate-skeleton guard ([`outputs/identity.tsv`](outputs/identity.tsv)):** `0` held pairs across all `344` individuals.
- **Positive controls ([`outputs/relationships.tsv`](outputs/relationships.tsv), [`outputs/summary.tsv`](outputs/summary.tsv)):** In `main` (`n = 344`), `8 / 8` focal archive relative pairs (`Tell el-Hesi`, `Betxí`, `Barç`, `Tilbeşar Höyük`, `Stratonikeia-and-Lagina`, `Stratonikeia-West-Church`, and two pairs at `Çapalıbağ`) and `1 / 1` cross-boundary `1000 CE` seam pair (`I14790.AG [roman_anatolia, 1000 CE] × I14791.AG [focal, 1008 CE]` at Oylum Höyük, `z = 32.40`, `z_tv = 23.72`, `20/20` stable) triggered and replicated at `19–20 / 20` forward/reverse seeds. In the `focal_only` sensitivity check (`n = 288`), `7 / 8` focal controls and `1 / 1` seam control triggered (`I20327 × I20329` sat on the `0.95` ratio edge at `ratio = 0.9502`, `z = 7.27`, still `19/20` stable).

## 2. Reproducible Focal `>= 12 cM` Discoveries & Pedigree Trios

Across `14` focal triggers in `main` ([`outputs/main_leads.tsv`](outputs/main_leads.tsv), [`outputs/main_windows.tsv`](outputs/main_windows.tsv)), **`11` pairs** meet every reproducibility and transversion criterion (`8` archive controls + `3` Portuguese pairs unannotated in `AADR v66.p1`):

| Pair | Site & Country | Date | `z` / `z_tv` | `ratio` / `ratio_tv` | 20-seed votes (fwd/rev) | Status & Pedigree Note |
|---|---|---|---:|---:|---:|---|
| `I13835 × I13837` | Barç, Albania | `1644–1797` / `1481–1635 calCE` | `42.20 / 36.07` | `0.730 / 0.720` | `20 / 20` | Archive `1.0d` daughter–mother (two pubs; `9`-yr burial gap, `91`-yr birth overlap) |
| `I11094 × I11095` | Tell el-Hesi, Israel | `1400–1700 CE` | `37.12 / 24.64` | `0.735 / 0.731` | `20 / 20` | Archive `1.0d` sisters (`mt = J2b1a`) |
| **`LP114_3 × LP114_4`** | **São Miguel de Odrinhas, Portugal** | `1100–1600 calCE` | **`36.07 / 27.25`** | **`0.751 / 0.738`** | **`20 / 20`** | **1st-degree (`M × F`), unannotated in AADR** (`Roca-Rada 2025` churchyard) |
| **`LP111_5 × LP111_6`** | **Torre Velha, Portugal** | `500–1800 calCE` | **`35.43 / 25.57`** | **`0.751 / 0.742`** | **`20 / 20`** | **1st-degree (`F × M`), unannotated in AADR** (`Roca-Rada 2025` churchyard) |
| `I20140 × I20141` | Stratonikeia-and-Lagina, Turkey | `1031–1200 CE` | `32.42 / 24.52` | `0.783 / 0.778` | `20 / 20` | Archive `1.0d` siblings (`M × M`, `mt = X2e1a`, `R-L51 / R-FGC24138`) |
| `I14650 × I14651` | Tilbeşar Höyük, Turkey | `1100–1300 CE` | `30.81 / 19.30` | `0.759 / 0.744` | `20 / 20` | Archive `1.0d` father–son (`G-PH311 / G-PH1780`) |
| `I20329 × I20570` | Çapalıbağ, Turkey | `1450–1650 CE` | `16.72 / 13.42` | `0.891 / 0.888` | `20 / 20` | Archive `2.5d` (`F × F`, `MM_C09` center with `I20327`) |
| `I20142 × I20143` | Stratonikeia-West-Church, Turkey | `1200–1400 CE` | `9.78 / 6.46` | `0.930 / 0.930` | `20 / 20` | Archive `2.5d` (`F × M`) |
| **`LP114_3 × LP114_5`** | **São Miguel de Odrinhas, Portugal** | `1100–1600 calCE` | **`8.84 / 6.32`** | **`0.933 / 0.924`** | **`20 / 20`** | **~3rd-degree (`M × M`, distinct Y `J-Y60973` vs `J-CTS5338`), unannotated in AADR** |
| `I20327 × I20329` | Çapalıbağ, Turkey | `1450–1650 CE` | `8.17 / 6.18` | `0.947 / 0.948` | `20 / 20` | Archive `2.5d` (`M × F`) |
| `I12514 × I12515` | Palau Castell de Betxí, Spain | `1025–1300 CE` | `7.83 / 5.46` | `0.943 / 0.939` | `19 / 19` | Archive `2.5d` (`M × M`, shared `Y = J-Y21862`) |

*Attribution note:* The three Portuguese pairs (`LP114_3 × LP114_4`, `LP114_3 × LP114_5`, `LP111_5 × LP111_6`) carry `Family relations = '..'` in `AADR v66.p1` because `Roca-Rada et al. Genome Biology 2025` is ingested as `PROVISIONAL_PASS`; they represent within-churchyard kinships from sites analyzed for local relatedness in that publication rather than previously unsequenced samples.

- **São Miguel de Odrinhas trio (`MM_C12`: `LP114_3`, `LP114_4`, `LP114_5`, [`outputs/trios.tsv`](outputs/trios.tsv)):** `LP114_4 × LP114_5` shows no excess sharing (`ratio = 0.991`, `z = 1.16`, `GK all = unrelated`). Joint unordered 152-history fitting (`fit_unordered_trio`) selects **one unique pedigree topology (`n_within_2ll = 1`) on both all markers (`peak_ll = 731.0`, `+56.7 LL` over single pair) and transversions (`peak_ll = 464.2`, `+33.1 LL`)**: **`LP114_3:separate_1_3`**, placing `LP114_3` between a 1st-degree relative (`LP114_4`) on one parental side and a 3rd-degree relative (`LP114_5`, carrying a distinct Y branch) on the other.
- **Çapalıbağ trio (`MM_C09`: `I20327`, `I20329`, `I20570`):** `I20327 × I20570` is unrelated (`ratio = 0.999`, `z = 0.09`), centering the triad on `I20329` (`I20329:separate_3_2` all markers, `+101.6 LL`; `I20329:branches_3_2 / descent_3_2 / reverse_3_2` on transversions, `+77.2 LL`).

## 3. Extended Kindred at Ottoman Barç, Distant Discoveries & Ancestry Exclusions

Scoped distant-kinship auditing ([`outputs/distant_leads.tsv`](outputs/distant_leads.tsv), [`outputs/distant_loco.tsv`](outputs/distant_loco.tsv), [`outputs/distant_substitutions.tsv`](outputs/distant_substitutions.tsv)) evaluated `11` nominated pairs plus `7 / 7` relaxed cross-site probes (`0` relaxed cross-site 4-way hits):

- **Four-person two-publication kindred at Ottoman Barç, Albania (`MM_C03`: `I13833`, `I13835`, `I13836`, `I13837`):** Beyond the annotated `1.0d` mother–daughter pair (`I13837.AG × I13835.AG`), two `Akbari et al. Nature 2026` burials unannotated in `AADR` connect directly into the same local pedigree:
  - `I13833.AG.TW` (`M`, `Y = J-Y18404`, `mt = X2e1`) triggered against both mother `I13837` (`z = 9.09`, `z_tv = 7.66`, `genome`) and daughter `I13835` (`z = 7.84`, `z_tv = 5.99`, `chr3:83–120 cM` and `chr6:75–115 cM`), with unordered trio fitting favoring `I13837:branches_3_1` (`+94.6 LL` all / `+52.7 LL` TV over single pair).
  - `I13836.AG.TW` (`F`, `mt = J1c1b`, `1452–1619 calCE`) shares **`44.34 cM`** of 4-way pHMM tracts (`chr11:42.85–70.40 cM`, `chr5:111.69–128.48 cM`) with `I13835` (`GK all = +57.89 LL`, `TV = +52.01 LL`, `22/22` LOCO, `6/6` substitution classes balanced at `0.54–0.76`), **`15.07 cM`** on `chr12` with `I13833` (`GK all = +32.81 LL`, `TV = +23.50 LL`, `22/22` LOCO), and distant sharing with `I13837` (`GK all = +23.73 LL`, `TV = +10.26 LL`, `22/22` LOCO), pointing to an extended rural kindred / modest village endogamy at post-medieval Barç.
- **Byzantine Stratonikeia-West-Church (`MM_C08`: `I20145 × I20147`):** Unannotated within-site pair (`1200–1400 CE`, `mt = HV7 / R0a`, `z = 2.60`, `z_tv = 2.14`) supported by `pedigree_model` (`143.5 cM` all, `76.5 cM` TV) and `Genetic Kinship` (`all = +16.00 LL`, `TV = +26.67 LL`, `22/22` LOCO, `5/6` substitution classes showing both-allele excess).
- **Ancestry-structure rejections & `ds.minus` transversion safeguard ([`outputs/ds_minus_tv_screen.tsv`](outputs/ds_minus_tv_screen.tsv)):**
  - Cross-site Iberian pairs `I3810` (`Granada`, `1500–1600 CE`, `mt = L2e1`) × `LP115_5` (`Loulé`, `1200–1300 calCE`, `397.5 km`, `z = 6.33`) and `I7427` (`Granada seam_anchor`, `900–1000 CE`, `Y = E-M2`) × `LP115_5` (`392.4 km`, `z = 5.14` in `focal_only`) were both rejected by the asymmetry guard (`original = asymmetric`, `joint = 0`, `200`-year burial gap; shared North/Sub-Saharan African ancestry).
  - Cross-site Anatolian pairs pairing `MA2195` (`Kalehöyük`, `ds.minus`, `mt = D4j`) with Ottoman `Çapalıbağ` (`I20328`, `I20323`, `I20570`, `548.5 km`, `z = 3.92–4.32`) yielded `original = asymmetric`, `0.0 cM` 4-way tracts, and genome-wide substitution ratios `1.02–1.05` (`> 1.0`) against focal Mediterranean references, reflecting shared East Eurasian/Turkic ancestry rather than biological kinship.
  - Across all `16` untreated (`ds.minus`) focal burials (`9` Crusader Sidon, `4` Apulia, `2` Kalehöyük, `1` Boğazköy), the dedicated transversion-only screen recorded `0` triggers (`0` within-site or cross-site kin).

## 4. Portable Panel Export & 17-Panel Cross-Panel Lineages

- **Standalone portable panel ([`outputs/panel.jsonl`](outputs/panel.jsonl), [`outputs/evidence.jsonl`](outputs/evidence.jsonl)):** Digest `ea1d89b329437dd60c3cba7a72c1d7f50afa056e4e96a7a734916103b6fdf5c1`, `170` focal people (`I20571.AG` aligned to `jewish.jsonl` with `review = "none"`), `11` reproducible `>= 12 cM` links, `170` birth ranges, and `11` pedigree arms (`8` `recorded`, `3` `screen_segment`, `0` `hold`).
- **17-panel lineage comparison (`073ec56a...`, [`outputs/lineage_matches.tsv`](outputs/lineage_matches.tsv), [`outputs/trees.tsv`](outputs/trees.tsv)):** Incorporating `6` focal `PRJEB53564` mtDNA recoveries automatically from Study 43's canonical `supplemental_lineages.tsv` (`R1223`, `R1225`, `R3361`, `R3482`, `R9918`, `R9920`), cross-panel comparison against all `5,058` profiles in `genetic-networks` retained `4,597` branch-compatible matches (`4,399` within `180` years; `312` exact `<= 180 yr` including `103` exact Y-DNA matches and an exact `mt = U4a2` match at `gap = 0 yr` between medieval Valencia `I12644.AG` and `1348 CE` Tàrrega `ROQ2`), and extended `trees.tsv` from `4,522` to **`4,653` nodes** (`+131` nodes).

## 5. Reproducibility

- Cohort freeze: `python3 -B 44_medieval_mediterranean/cohort.py --archive <AADR_DIR> --registry <GENETIC_NETWORKS_RELEASE>`
- Kinship screen & export (`geekom`, `~2 min`): `python3 -B 44_medieval_mediterranean/score.py --archive <AADR_DIR> --builder <DISCOVERY_DIR> --workers 14`
- 17-panel lineage comparison & tree extension: `python3 -B 44_medieval_mediterranean/lineages.py --registry <GENETIC_NETWORKS_DIR> --builder <DISCOVERY_DIR> --refs 21_lineage_branches/work/refs`
- Offline verification (`< 1 s`): `python3 -B 44_medieval_mediterranean/verify.py --builder ../genetic-network-discovery`
