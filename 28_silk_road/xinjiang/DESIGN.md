# Substudy 28C Design — Full Xinjiang Kinship Screen (`28_silk_road/xinjiang/`)

This design pre-registers the cohort inclusion rules, stratified reference fits, duplicate/identity guards, positive controls, multi-person pedigree tests, and publication cross-checks for the full *Kumar et al. (2022, Science)* Xinjiang cohort (`doi:10.1126/science.abk1534`) **before** scoring.

## 1. Motivation & Public Data Scope

During the Hetian background-rank audit ([`../hetian/outputs/background_comparison.tsv`](../hetian/outputs/background_comparison.tsv)), two pairs among the 95 non-Hetian `KumarFuScience2022` Xinjiang reference genomes—`C4132 × C4127` (Abusanteer, Yili Region) and `C830 × C833` (Zhagunluke / Zaghunluq)—showed extensive transversion-replicated sharing (`1,587.5 cM` / `1,305.0 cM` TV and `711.0 cM` / `534.5 cM` TV at `cost = 6`) despite carrying `..` in `AADR v66.p1` `Family relations`. Across all 153 unique `PASS` non-damage-restricted `KumarFuScience2022` individuals in `AADR v66.p1` (spanning 38 sites from the Bronze Age through the Historical period), only 4 rows carry AADR col-31 family labels (`Tuoganbai` `C1699/C1700/C1701/C1702/C1703/C1704` and `Hetian` `C390/C402`).

- **Genotypes:** Read-only public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`; zero sequencing downloads; raw CNCB GSA-Human `PRJCA005576` alignments are controlled access).
- **Toolkit:** Full two-repository workflow (`03_adaptive_kinship` + `genetic-network-discovery` pinned at `9918977b19a82bdccd97ec60a1e3246dcb81660a`), compared against `genetic-networks/current` (`837` people).

## 2. Cohort Eligibility & Era-Stratified Sensitivity Fits

- **Inclusion criteria:** `publication == "KumarFuScience2022"`, present in `.ind`, `ASSESSMENT` starts with `PASS`/`MERGE_PASS`/`PROVISIONAL_PASS`, not damage-restricted (`not (_d / _pmd)`), `>= 10,000` 1240K SNPs, valid mean date (`BP`), deduplicated by `Master ID` keeping the highest-SNP assay (`excluded.tsv` records all rejected/alternate libraries).
- **Expected roster:** `n = 153` unique individuals across `38` Xinjiang sites (`11,628` pairs):
  - **Era breakdown:** `26` Bronze Age (`BP > 2800`), `109` Iron Age (`1800 <= BP <= 2800`), `18` Historical (`BP < 1800`).
- **Three pre-registered fits:**
  1. **`main` (`all_xinjiang`, `n = 153`, `11,628` pairs):** Full cohort allowing `03_adaptive_kinship` to learn Bronze Age vs. Iron Age/Historical and regional Tarim/Dzungaria substructure across held-out chromosome rotations.
  2. **`ia_hist` (`n = 127`, `BP <= 2800`, `8,001` pairs):** Iron Age and Historical sites isolated from Bronze Age Tarim Basin (`Xiaohe`/`Gumugou`) substructure.
  3. **`bronze_age` (`n = 26`, `BP > 2800`, `325` pairs):** Bronze Age Xinjiang evaluated on its own background.

## 3. Pre-Registered Checks & Classification Rules

1. **22-Autosome Identity & Duplicate Audit:** Compute normalized mismatch ratios across all 22 autosomes for all `11,628` pairs. Any pair with `< 22` observed autosomes or `maximum <= 0.65` is placed on `identity_hold` and audited separately (checking skeletal code, site, sex, Y/mtDNA) before any biological interpretation.
2. **Adaptive Screen & 20-Seed Stability (`03_adaptive_kinship`):**
   - Run `adaptive.cross_fit`, `apply_quality`, `regional.regional_fit`, and `stability.execute` (20 randomized priority draws + 20 density-matched controls) on every pair passing the adaptive trigger (`z >= 4.43`, `z_tv >= 2.0`, `ratio <= 0.95`), every documented AADR control pair, and any cross-site pair (`>= 10 km`) with `z >= 3.5` and `z_tv >= 2.0`.
   - Repeat stability in reverse thinning order (`reverse=True`) for all qualifying pairs to check marker-orientation invariance.
   - Require `joint == 1`, `priority_votes >= 11/20` (both forward and reverse reported), `observed < expected` mismatch on both all markers and transversions, and excess matching on both reference and alternate alleles inside the consensus window (and genome-wide).
3. **Geography, Chronology & Publication Provenance Audit:**
   - Compute great-circle distance (km) from AADR coordinates and calendar overlap for every flagged pair, explicitly separating **within-site (`< 10 km`)** from **cross-site (`>= 10 km`)** pairs.
   - Cross-check every flagged pair against *Kumar et al. (2022, Science)*'s published kinship records before characterizing any pair as newly reported vs. omitted from AADR col-31 annotations.
4. **Pairwise Single-Allele IBD (`pedigree_model.py`) & Joint Multi-Person Pedigrees (`genetic_kinship.fit_trio`):**
   - Compute `0.02 cM` single-allele `all`, `ts`, and `tv` IBD spans (`cost = 10`) for every triggered pair against pseudo-haploid outside-family Xinjiang representatives.
   - For every connected family cluster of `>= 3` individuals (both within-site and cross-site), run `genetic_kinship.fit_trio` (all 70 trio histories on unspaced `0.05 cM` all-marker and transversion-first maps) to evaluate three-person topologies and degree consistency.
5. **Uniparental Lineage Check & Portable Panel Export:**
   - Compare all members of triggered Xinjiang family clusters against the 837-person `genetic-networks/current` release (`genetic_network.lineages`, YFull 14 & PhyloTree RSRS 17.2).
   - Export a standalone validated `28_silk_road/xinjiang/outputs/panel.jsonl` and `evidence.jsonl` containing only qualifying pairs passing identity, genome-wide, reproducible-segment (`>= 11/20`), both-allele, and chronological review (without modifying `genetic-networks/current`).
6. **Offline Regression Verification (`xinjiang/verify.py`):** Independently validates hashes, roster/exclusion counts, identity holds, control recovery, cross-fit consistency, trio summaries, and `panel.jsonl` schema conformance.

## Correction to the stability test

The original stability call repeated the same marker draws in reverse
pair scheduling order. The vote columns document a deterministic replay.
They leave the proposed marker orientation check open. Preserve all
original calls and require agreement between the replay columns.
