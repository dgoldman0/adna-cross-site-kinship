# Study 46 Pre-Registration: Full 19-Panel Cross-Panel Network Scan (`6,088` Historical Profiles)

**Directory:** `46_network_sweep/`
**Date frozen:** `2026-12-23` (prior to cross-panel autosomal scoring)
**Registry release:** `genetic-networks` immutable 19-panel release `cd1cc150202b1515f8860c976a29541755f3b283436b996a08c0a5ac684f043a` (`ef9e070`)
**Public genotype archive:** `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, read-only `2M` matrix covering `5,898 / 6,088` profiles = `96.9%`; the remaining `190` non-AADR profiles—`184` Carrión et al. Cell 2026 Iberian genomes and `6` Tàrrega `ROQ*` Jewish genomes—enter the uniparental and pedigree graph sweep)
**Toolkit pin:** `Genetic Network Discovery` (`0637720`)

---

## 1. Motivation & Scope

The last full cross-panel sweep (Study 27, `27_registry_update`) covered `837` distinct historical profiles across five panels (`jewish`, `pacific`, `mediterranean`, `lake_sevan`, `middle_east`). Subsequent regional studies (`dulan`, `xinjiang`, `xiongnu_mongolia`, `iron_age_kazakhstan`, `roman_iberia`, `roman_italy`, `roman_balkans`, `roman_anatolia`, `punic_greek_med`, `carpathian_migration`, `aegean_anatolia_ba`, `iron_age_nw_europe`, `medieval_mediterranean`, `medieval_nw_europe`) plus the Norwich Jewish release and Study 43's BAM-recovered `PRJEB53564` mtDNA standard have expanded the merged collection `7.3×` to **`6,088` distinct historical profiles (`5,770` starts, `2,120` measured pairs, `4,700` intervals, `29` holds, `5,590` projected lineage placements)**.

Many adjacent panels share temporal and geographic borders (`carpathian_migration × medieval_nw_europe`, `carpathian_migration × roman_*`, `iron_age_nw_europe × punic_greek_med / roman_* / steppe`, `medieval_mediterranean × roman_* / medieval_nw_europe`, `aegean_anatolia_ba × punic_greek_med / mediterranean / lake_sevan / middle_east`, `jewish × all European/Mediterranean panels`) that have never been systematically cross-screened genome-wide at once.

Study 46 executes two coupled, reproducible sweeps on the pinned `19`-panel release:

### Part A — Complete 19-Panel Uniparental & Graph Sweep (`sweep_lineages.py`)
1. Enumerate all **disjoint cross-panel pairs** (zero panels in common, excluding the `29` reviewed holds) among all `6,088` people matching on exact or projected nested Y-DNA (`2,101` placed) or mtDNA (`3,489` placed, including `107` projected Study 43 `PRJEB53564` BAM recoveries) within `180` years of minimum possible birth gap (`early - 100 .. late`).
2. Produce full cross-panel matrices (`outputs/lineage_panel_counts.tsv`), exact dual-system matches (`Y + mt` exact `<= 180 yr`), exact `<= 180 yr` Y and mt inventories (`outputs/lineage_exact_180yr.tsv`), and graph/modern-placement statistics (`outputs/graph_summary.tsv`).

### Part B — Complete `5,898`-Person (`17.39M`-Pair) Cross-Panel Autosomal Duplicate & Kinship Scan (`scan_autosomal.py`)
1. **Complete 22-autosome cross-panel duplicate-skeleton guard (`outputs/cross_panel_identity.tsv`):** Evaluate per-chromosome normalized mismatch rates across ALL `17,390,253` pairs (all dates, all `19` panels) to catch any unannotated cross-panel duplicate skeleton, re-sequenced individual, or identical twin (`median <= 0.60` or `max <= 0.65` across `>= 20/22` autosomes).
2. **Out-of-fold 3-chromosome-fold rank-`25` SVD population-structure screen (`outputs/control_calibration.tsv`, `outputs/cross_panel_triggers.tsv`):**
   - Partition autosomes into 3 disjoint folds ($c \bmod 3 \in \{0, 1, 2\}$) during a single exact `22`-chromosome GEMM pass (all `1.23M` autosomal SNPs + `~250k` transversions).
   - For each fold $f$, fit a rank-`25` symmetric truncated eigendecomposition on the mismatch matrix from the other two folds ($c \bmod 3 \neq f$), scaled to fold $f$'s global mean mismatch, producing an out-of-fold expected mismatch rate $\hat{P}^{(f)}_{ij}$ with zero fold-$f$ information leakage.
   - Aggregate expected mismatches $E_{ij} = \sum_f \mathrm{ov}^{(f)}_{ij}\hat{P}^{(f)}_{ij}$ and observed mismatches $O_{ij} = \sum_f d^{(f)}_{ij}$ for both all SNPs and transversions, and calibrate the empirical overdispersion inflation factor from the MAD of non-linked pairs.
   - **Built-in empirical calibration:** Measure exact recovery of the `~2,000+` existing within-panel `merged.jsonl` measured links (`outputs/control_calibration.tsv`) inside the exact same matrix before interpreting any cross-panel hit.
3. **Stage-2 multi-method deep validation (`outputs/cross_panel_validated.tsv`, `outputs/cross_panel_loco.tsv`, `outputs/cross_panel_substitutions.tsv`, `outputs/cross_panel_trios.tsv`, `outputs/cross_panel_tracts.tsv`):**
   - Nominate cross-panel disjoint pairs (`overlap_all >= 20,000`, `overlap_tv >= 4,000`, non-held) meeting:
     - **Primary autosomal trigger:** `ratio_all <= 0.960`, `z_all >= 5.0`, `z_tv >= 2.5` (contemporary `min_birth_gap <= 250 yr`, plus top `50` regardless of date gap to catch misdated relatives or archival date errors), OR
     - **Lineage-prioritized trigger:** exact Y or exact mt (`<= 180 yr`) with `ratio_all <= 0.975`, `z_all >= 3.5`, `z_tv >= 2.0`, PLUS all `7` exact dual-lineage (`Y + mt`, `<= 180 yr`) pairs regardless of autosomal Z.
   - Score every nominated pair (up to `150` prioritized pairs) against a **pair-specific local ancestry reference pool** (`60` unrelated high-coverage peers drawn `30 + 30` from the two endpoints' own panels and matched macro-region) using:
     1. Ungated 4-way Stage-2 pHMM (`fwd/rev × all/tv` intersection, recording both `>= 12 cM` and `>= 8 cM` common tracts),
     2. `pedigree_model` (`all_c10` and `tv_c6` total `>= 12 cM`),
     3. `Genetic Kinship` pairwise degree ladder (`all` and `tv`),
     4. 22-chromosome LOCO jackknife and 6-class substitution audit (both genome-wide and inside `common_4way` tracts) for every pair passing `common_4way_longest >= 8.0 cM` or (`gk_all_llr >= 18.0` and `gk_tv_llr >= 8.0`),
     5. Unordered 152-history pedigree-amplified trios pulling in existing `merged.jsonl` relatives of either endpoint.
4. **Autosomal reconciliation of all exact cross-panel lineage matches (`outputs/lineage_exact_180yr.tsv`):** Attach each pair's live out-of-fold autosomal `overlap`, `ratio_all`, `ratio_tv`, `z_all`, `z_tv`, and validation status directly to every `<= 180 yr` exact cross-panel Y and mt match!
5. **Pre-registered novelty & Stage 3 rule:** Every surviving cross-panel biological discovery is checked against duplicate-skeleton criteria, `AADR` `Family relations`, and source publications before claiming novelty; any moderate-signal cross-panel discovery (`>= 10 km`) that benefits from diploid imputation is flagged for optional Stage 3 `GLIMPSE2 + ancIBD` review under the upfront cost–benefit gate rather than downloaded automatically.

---

## 2. Post-Hoc Sensitivity Extensions (Recorded Transparently After Primary Pass)

Two targeted follow-up passes were added after inspecting the primary Part B output (`scan_autosomal.py`):

1. **Uncapped cross-site and non-Carpathian seam audit (`audit_cross_site.py`):** In the primary pass, `169` within-cemetery `carpathian_migration × jewish` seam pairs (`km = 0.0`, caused solely by `29` Avar burials carrying `jewish` arms) filled the top-150 Stage-2 budget and crowded out `7` of `8` cross-site triggers and `9` of `16` lineage-nominated leads. `audit_cross_site.py` removed the 150-pair cap for all cross-site (`km >= 10 km`) triggers, all `6` AADR-scorable exact dual-lineage (`Y + mt`) pairs, all lineage-nominated elevated-$Z$ leads, and all `10` non-Carpathian within-site seam triggers (`Tarquinia`, `Oylum Höyük`, `Winterbourne Kingston`).
2. **Relaxed contemporary cross-site sweep and nearest-ancestry 30-peer validation (`relaxed_cross_site_scan.py`):** Because both Iron Age Steppe discoveries sat in `0.965 <= oof_ratio_all <= 0.970` (just above the primary `0.960` autosomal ceiling, initially surfaced via exact Y/mt matching), and because `74` contextual `jewish` arms lacked `birth` records in `context/merged/pedigrees.jsonl` (producing artificial `min_birth_gap_yr = 0` values in the primary table), `relaxed_cross_site_scan.py` parsed fallback calendar bounds for all `74` arms, swept the entire contemporary (`<= 250 yr`) cross-site (`km >= 10 km`) cross-panel window down to `oof_ratio_all <= 0.980, oof_z_all >= 5.0, oof_z_tv >= 2.5` (`20` pairs total across all `17.39M` pairs), and replaced broad panel-pooled references with **30 nearest-ancestry unrelated high-coverage peers** selected in the 25-dimensional SVD mismatch embedding, paired with a **15-peer segment null check** (`30` `endpoint × peer` + `105` `peer × peer` = `135` unrelated intervals per called tract) and nearest-30 unordered 152-history pedigree trios across the Karaganda Tasmola clan (`AKB001`, `NUR002`, `KSH001`, `KSH003`) × `C4255.AG.SG`.
