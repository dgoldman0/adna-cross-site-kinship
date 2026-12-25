# Study 55 Design — Unified Pan-Mediterranean `Adaptive Kinship` Screen (`55_pan_mediterranean`)

## 1. Objective & Hypothesis

Across Studies 4, 32, 34, 36, 41, and 44, historical Mediterranean burials (`3000 BCE – 1850 CE`) were screened inside eight separate regional and chronological `Adaptive Kinship` panels, while cross-panel Mediterranean comparisons were only ever evaluated by the coarse `8,173`-profile global rank-`25` OOF-SVD pre-screen (Study 53). Because non-imputed pseudo-haploid screening estimates allele frequencies (`2p(1-p)`), fits a `3`-fold recursive population tree (`<= 6` levels), learns `10 cM` regional mismatch adjustments, and masks provisional family components purely from the supplied cohort, pooling the Mediterranean basin into one synchronized cohort tests two questions:

1. **Cross-panel discovery:** Does devoting `Adaptive Kinship`'s full hierarchical tree, `10 cM` regional expectations, and `20`-seed marker-stability test exclusively to Mediterranean ancestry surface cross-panel maritime, Roman-imperial, or trans-chronological biological kinship missed by the global rank-`25` SVD?
2. **Cohort-sensitivity audit:** How does pooling `8` separate regional panels spanning `4,850` years affect recovery of the existing `145+` measured `merged.jsonl` links and `322+` pedigree controls—specifically, which controls are gained, lost, or quarantined by cross-fold prediction variance (`ptp > 0.06`) or `insufficient_peers` compared to the original single-panel fits?

## 2. Pre-Registered Cohort Definition (`cohort_spec.json`, `cohort_schema: 1`)

Extracted reproducibly from the `27`-panel harmonized genotype bundle (`53_network_sweep_27panel/work/merged_bundle`, `AADR v66.p1 2M` + `Carrión et al. Cell 2026 1240K`, zero raw heterozygotes) synchronized with the immutable `28`-panel `genetic-networks/current` release (`select_cohort.py both --sync strict`):

- **`focal` (`n = 1,602`):** All unique individuals in the eight historical Mediterranean panels:
  - `aegean_anatolia_ba` (`203`, `2992–1125 BCE`)
  - `mediterranean` (`85`, `1964 BCE – 1564 CE`, incl. Bronze/Iron Age Levant + Roman Mount Lebanon + `3DT26.SG` Levantine-origin York gladiator)
  - `punic_greek_med` (`396`, `950–201 BCE`, incl. Punic Tunisia `42` and Algeria `4`)
  - `roman_iberia` (`296`, `200 BCE – 1000 CE`, `112` AADR + `184` Carrión 2026)
  - `roman_italy` (`187`, `200 BCE – 1000 CE`)
  - `roman_balkans` (`186`, `200 BCE – 1000 CE`)
  - `roman_anatolia` (`79`, `200 BCE – 1000 CE`)
  - `medieval_mediterranean` (`170`, `1006–1850 CE`)
- **`anchor` (`n = 4`):** The four Mediterranean-basin burials owned exclusively by `jewish` in the merged release (`I33809.TW`, `I33893.TW` at `Hvar-Radošević`, Croatia; `I19500.AG` at `Rozovo`, Bulgaria; `I5696.SG` at `Obrežje`, Slovenia), closing the `Hvar-Radošević` Dalmatian kindred across the `jewish × roman_balkans` panel boundary.
- **Total synchronized cohort:** **`1,606` unique profiles** (`0` duplicate `master_id`s, `1,288,815` unordered pairs).
- **Pre-registered exclusion:** `maghreb_canaries` (`47` profiles) is excluded because `26/47` are Paleolithic–Neolithic Maghreb genomes (`-14,000` to `-3,700 BCE`: `TAF*`, `IAM*`, `I13901`, `I20824–22867`, `KEB*`, `ktg*`, `oub002`, `skh001`, `BOT.1`) and `21/47` are Atlantic Canary Island genomes (`CAN*`, `gun*`), with `37/46` `UDG = minus`; historical Punic/Roman North African burials are already represented inside `punic_greek_med` and `roman_anatolia`.

## 3. Positive Controls, Identity-Hold Controls & Guardrails

- **Identity-hold controls:** The `4` previously reviewed holds inside the `8` panels (`EV19.SG × EV7A.SG` Monteriggioni duplicate skeleton; `I3983.AG × I4054.AG`, `ldo048.SG × ldo249.SG`, and `ldo058.SG × ldo263.SG` high-endogamy 1st-degree holds) are retained as `PRIMARY` so we verify whether `Adaptive Kinship`'s built-in identity check catches them and whether any new cross-panel duplicate skeletons appear.
- **Measured link & pedigree recovery benchmark:** Every measured `merged.jsonl` link (`within` and `Hvar` cross-panel) and every `pedigrees.jsonl` recorded/screen/lead arm joining two cohort members is evaluated directly against the unified screen (`screen.tsv`, `all_pairs.tsv`, and `stability/pairs.tsv`).
- **`UDG = minus` / damage guardrails:** Only `5` of `1,606` profiles (`0.3%`: `VK535–538.SG`, `NUE001.SG`) carry `tv_only_guard = 1`, plus `1` `_d`-named library (`I20273_d.AG`). Any candidate touching a `tv_only_guard = 1` profile requires explicit transversion replication (`Z_tv`, `4`-way TV pHMM, `6`-class substitution balance).
- **Mixed-grid note (`2M` vs `1240K`):** `1,422` AADR profiles sit on `~1.24M` autosomal markers while `184` Carrión profiles sit on `~711k` shared markers; `Adaptive Kinship` scores every pair strictly on its jointly called overlap. Any new lead bridging `aadr_base × carrion` will be audited for allele-balance symmetry and `6`-class substitution ratios in Stage 2.

## 4. Execution & Stage-2 Audit Protocol

1. **Synchronized extraction:** Run `select_cohort.py both --sync strict` against `53_network_sweep_27panel/work/merged_bundle` and `genetic-networks/current` on `geekom` (`0` downloads, `< 1 GB` temp disk).
2. **Primary `Adaptive Kinship` screens:** Run `adaptive-kinship screen --all-pairs --moments` followed by `adaptive-kinship stability --moments --workers 16` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15`), plus a deterministic `--replay` verification on `screen` or `stability`.
3. **Cross-panel & sensitivity triage:**
   - Tabulate tree diagnostics (`nodes.tsv`, `validation.tsv`, `summary.tsv`), identity holds, and recovery vs. loss/quarantine across all `8` source panels plus `jewish` anchors.
   - Collect **all cross-panel triggers** (`screen` or `stability`), **all relaxed cross-panel candidates** (`scored`, `z_all >= 3.5`, `z_tv >= 2.0`, `ratio <= 0.97`, excluding known within-site seam splits like `Hvar`/`Tarquinia`/`Oylum Höyük`), and **top newly-surfaced unannotated within-panel triggers** not present in `merged.jsonl` or `pedigrees.jsonl`.
4. **Stage-2 deep audit (`stage2_validate.py`):** Run ungated `4`-way pHMM, `6`-class substitution balance, `30` nearest unrelated non-minus peers (`15`-peer `135`-interval null calibration), `pedigree_model`, and `22`-chromosome LOCO `Genetic Kinship` on every cross-panel and newly surfaced candidate (never promoting leads automatically without biological, chronological, and substitution-balance verification).
5. **Synchronized lineage sweep:** Run `genetic_network.lineages` on the extracted standalone Pan-Mediterranean graph (`lineages.jsonl` + `projection.jsonl`) to check cross-panel `<= 180 yr` exact Y/mtDNA matches against all autosomal candidates.
