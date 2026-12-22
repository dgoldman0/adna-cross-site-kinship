# Study 28 Design — Common Era Silk Road Kinship Follow-Up (`Dulan` and `Hetian`)

This design registers the inclusion rules, reference panels, positive controls, toolkit checks, and reporting thresholds **before** scoring [`28_silk_road/`](README.md).

## 1. Scientific Scope & Exploratory Provenance

An exploratory zero-download scan of Common Era Silk Road genomes (`300–1600 CE`) in public `AADR v66.p1` surfaced **two unannotated within-site kinship leads** alongside an annotated within-site control:

1. **Dulan Wayan Reservoir, Qinghai (`605–884 calCE`, *Zhu et al. 2022, iScience*, `doi:10.1016/j.isci.2022.105636`):**
   - Exploratory lead: **`BB2005.SG × BB2011.SG`** (unannotated in AADR `Family relations`; *Zhu et al.* reported no relationships "closer than second-degree" using `lcMLkin`).
   - All 10 published Wayan Reservoir burials (`BB2004.SG`–`BB2013.SG`, `17,041–562,875` SNPs on 1240K) are evaluated exhaustively (`45` within-site pairs).
2. **Hetian / Khotan Antiquity, Luopu County, Xinjiang (`200–400 CE`, *Kumar et al. 2022, Science*, `doi:10.1126/science.abk1534`):**
   - Exploratory lead: **`C388.AG × C392.AG`** (unannotated in AADR `Family relations`, carrying compatible `R1a-Z93` / `R-Z2124` paternal branches in updated AADR annotations and an exploratory `~25 cM` low-mismatch tract on chromosome 5).
   - Documented within-site positive control: **`C390.AG × C402.AG`** (`1.0d:C390:C402` in AADR `Family relations`).
   - All 8 distinct Luopu County Hetian burials (`C387.AG`, `C388.AG`, `C389.AG`, `C390.AG`, `C392.AG`, `C393.AG`, `C401.AG`, `C402.AG`; `28` within-site pairs) are evaluated exhaustively. Alternate/damage-restricted libraries of `C390` (`C390_alt1.AG`, `C390_alt2.AG`, `C390_d.AG`) are audited in `excluded.tsv` and never mixed with primary scoring.

Both sites are kept in separate site panels (`dulan/` and `hetian/`) so each site is scored against its own ancestry-matched reference populations.

## 2. Public Data Boundary & Provenance

- **Genotypes & metadata (read-only, zero sequencing downloads):** Public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`): `v66.p1_1240K.aadr.PUB.anno`, `v66.p1_2M_compatibility.aadr.patch.PUB.ind`, `v66.p1_2M_compatibility.aadr.patch.PUB.snp`, and `2M.geno.zst`. File paths are supplied via CLI flags; SHA-256 digests are recorded in [`outputs/inputs.tsv`](outputs/inputs.tsv).
- **Toolkit versions:**
  - Pairwise adaptive/stability/pedigree engine: `03_adaptive_kinship/` (pinned Viking segment pilot `PILOT_HASH = b10a8747538d22e7943730a2867d74466f26f1307fea8842ad7191d83f4190ab`).
  - Multi-person joint pedigree & uniparental lineage toolkit: `genetic-network-discovery` (`9918977b19a82bdccd97ec60a1e3246dcb81660a`).
  - Historical registry comparator: `genetic-networks/current` (`837` distinct historical people, release `d59993f6d77ef741a91fb700c0747d34860d5278f9ede1f77550eba7f4d290c5`), plus pinned YFull 14 (`y.json`) and PhyloTree RSRS 17.2 (`mt.xml`) reference trees.

## 3. Cohort Eligibility & Multi-Reference Sensitivity Design

Because `03_adaptive_kinship` requires at least 12 primary individuals and at least six effective outside peers per person in every rotation, each small focal site is paired with **multiple independent public reference panels** (all filtered strictly to `PASS`/`MERGE_PASS`/`PROVISIONAL_PASS`, non-damage-restricted `not (_d / _pmd)`, present in `.ind`, and deduplicated by `Master ID` keeping the highest-SNP assay):

### Substudy A — Dulan Wayan Reservoir (`dulan/`)
- **Focal individuals:** All `China_Qinghai_DulanWayanReservoirSite_*` (`ZhuWeniScience2022`) with `>= 10,000` 1240K SNPs (`n = 10`: `BB2004`–`BB2013`).
- **Fit 1 (`main`, Tibetan Plateau & Qinghai):** Ancient `China_Tibet_*` and `China_Qinghai_*` (excluding Dulan), `200 <= BP <= 4500`, `>= 150,000` SNPs (`n = 113` references; `123` total, containing `28` documented AADR positive-control pairs across 1st–2.5th degrees).
- **Fit 2 (`nepal`, Himalayan Nepal sensitivity):** Ancient `Nepal` (`200 <= BP <= 4500`, `>= 150,000` SNPs; `n = 29` references; `39` total, containing `5` documented AADR positive-control pairs across 1st–2.5th degrees).
- **Fit 3 (`north_china`, Northern China lowland sensitivity):** Ancient `China_NorthernChina_*`, `China_Henan_*`, `China_Shandong_*`, `China_Shaanxi_*`, `China_Gansu_*` (`400 <= BP <= 3500`, `>= 150,000` SNPs; `n = 20` references; `30` total).

### Substudy B — Hetian / Khotan Antiquity (`hetian/`)
- **Focal individuals:** All `China_Xinjiang_Hetian_*` from `KumarFuScience2022` with `>= 10,000` 1240K SNPs (`n = 8`: `C387`, `C388`, `C389`, `C390`, `C392`, `C393`, `C401`, `C402`, including documented `1.0d` control `C390 × C402`).
- **Fit 1 (`main`, Xinjiang same-study):** Other `KumarFuScience2022` Xinjiang Iron Age & Historical genomes (`1 <= BP <= 2600`, excluding Hetian), `>= 150,000` SNPs (`n = 95` references; `103` total, matching capture assay and processing pipeline).
- **Fit 2 (`central_asia`, Central Asian Steppe sensitivity):** Ancient `Kyrgyzstan` and `Kazakhstan` (`400 <= BP <= 2300`, `>= 200,000` SNPs; `n = 123` references; `131` total, containing `6` documented AADR positive-control pairs across 1st–2.5th degrees).

Documented AADR family clusters in reference panels are recorded in `relationships.tsv` and assigned distinct `family` IDs so `03_adaptive_kinship` holds out known relatives when training allele-frequency / population-hierarchy expectations while still scoring them as positive controls.

## 4. Pre-Registered Analysis Stages & Decision Criteria

1. **22-Autosome Identity & Duplicate Audit:** Compute pairwise mismatch rates on each autosome `1..22` normalized by the outside-family median. Any pair with `< 22` observed chromosomes or `maximum <= 0.65` across all 22 autosomes is placed on `identity_hold` and excluded from kinship calling.
2. **Adaptive Screen & 20-Seed Marker-Priority Stability (`03_adaptive_kinship`):**
   - Run `adaptive.cross_fit`, `apply_quality`, `regional.regional_fit`, and `stability.execute` (20 randomized priority draws + 20 density-matched controls) on every within-site focal pair and every documented AADR positive control in each reference fit.
   - Standard thresholds (unchanged from `03_adaptive_kinship/METHOD.md`): genome-wide flag requires `z >= 4.43`, `z_tv >= 2.0`, `ratio <= 0.95`, non-`check_identity`, and excess sharing on both reference and alternate alleles across both marker sets. Reproducible segment support requires `joint == 1`, `priority_votes >= 11` (of 20), and `observed < expected` mismatch on both all markers and transversions inside the consensus window.
   - Report both **genome-wide leads** and **reproducible-segment leads** separately (explicitly recognizing that `z >= 4.43` can miss distant 3rd–5th degree relatives that share a single long IBD tract, and conversely lower-coverage close relatives can pass genome-wide without accumulating a 12 cM transversion-replicated stretch).
3. **Single-Allele IBD Intervals & 31-Model Pairwise Pedigree Simulation (`03_adaptive_kinship/pedigree_model.py`):**
   - Using strictly pseudo-haploid (`alleles in {0, 2, 3}`), outside-family reference representatives (`ones + zeros >= 14`, `ones >= 2`, `zeros >= 2`), compute `0.02 cM`-thinned single-allele IBD1 log-likelihood segments separately for `all`, `ts` (transitions), and `tv` (transversions) on `BB2005 × BB2011`, `C388 × C392`, `C390 × C402`, and any additional focal pair that passes either the adaptive trigger or `priority_votes >= 11`.
   - Run the 31-model diploid Mendelian gene-dropping simulation (`single_only=True`, `8,192` replicates per model, `SEED = 2459124592`, verifying transmission balance within `6 SE`) and rank models by nearest-neighbor tail probability on `(total8, total12, n12, longest)`.
4. **Joint Three-Person Pedigree Tests (`genetic-network-discovery` `genetic_kinship.fit_trio`):**
   - Test every third burial at Dulan (`8` candidates paired with `BB2005` and `BB2011`) and every third burial at Hetian (`6` candidates paired with `C388` and `C392`, and `6` paired with `C390` and `C402`) using all 70 trio histories (`genetic_network.pedigrees.families()`) on unspaced `0.05 cM` all-marker and transversion-first maps, reporting whether any third individual improves likelihood over an unrelated third person (`margin >= 2.0` natural log-likelihood units on both marker maps).
5. **Uniparental Lineage & Date Comparison (`genetic-network-discovery` `genetic_network.lineages`):**
   - Compare all 10 Dulan and 8 Hetian uniparental lineages and calibrated burial date ranges against the 837-person `genetic-networks/current/merged.jsonl` release using pinned YFull 14 and PhyloTree RSRS 17.2 trees, distinguishing exact matches, nested branch matches, and overlapping burial intervals (`<= 180` years minimum birth gap).
6. **Portable Panel & Registry Policy:**
   - Emit a local portable `outputs/panel.jsonl` inside `28_silk_road/<site>/` **only** if at least one within-site pair passes the full genome-wide + reproducible-segment (`priority_votes >= 11/20`) + both-allele + identity criteria across reference fits (and satisfies chronological compatibility). Do not modify `genetic-networks/current/merged.jsonl` inside this study.
7. **Verification (`verify.py`):** Standalone offline regression script verifying manifest SHA-256 digests, cohort/exclusion counts, positive-control recovery, internal table consistency, and negative/caveat reporting without requiring the raw genotype matrix.

## Calendar correction and seven-panel replay

This amendment follows the original 103 scores and precedes rescoring.
Preserve the original results in Git at e2787ea. The five-panel comparison
uses the registered 837-person release d59993f6. The later comparison uses
the 1,000-person release dcf30796. Verify the manifest and every registry
input. For both, use Discovery's calendar, giving reviewed birth bounds
precedence and allowing ages 0–100 years for explicit burial bounds. Leave
held or unknown dates outside temporal selection.

Keep disjoint panel memberships with a Dulan or Xinjiang endpoint, with
no identity hold and reported, unflagged calls. Match identical labels or
direct ancestry on the pinned projection. Preserve identical unprojected
names as label matches. Within 180 years include all exact matches, all
Dulan–Xinjiang comparisons and nested Y matches at depth at least 27
(root zero) with intersecting possible birth years. The corrected roster
has 107 pairs. This amendment is retrospective and cannot validate the
selection rule.

Recompute the entire set with the original 60 highest-coverage Xinjiang
non-target references and the original all-marker and transversion
fits. Require a disposition for every target. Check the shared Himera
comparison against the archived result and retain the underlying study's
positive controls. These are exploratory comparisons with one common
reference pool. Neither a compatible date nor a lineage label identifies
a recent relative. Keep the results outside the exported network.

For ordinary stability the two saved orders replay the same 20 marker
draws. Require identical results under reversed pair scheduling. Only
explicit thinning from opposite ends tests marker direction.
