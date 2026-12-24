# Study 49 Pre-Registration: Full 22-Panel Cross-Panel Network Scan (`6,463` Historical Profiles)

**Directory:** `49_network_sweep_22panel/`
**Date frozen:** `2026-12-24` (prior to cross-panel autosomal scoring)
**Registry release:** `genetic-networks` immutable 22-panel release `d9ddd37cd2a9c5d9e5466706c9f0d8bbc1c789629c45fbaa80bf65ef146f8d9c` (`4fe09cf`)
**Public genotype archive:** `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`, read-only `2M` matrix covering `6,273 / 6,463` profiles = `97.1%`, including `47/47` `maghreb_canaries`, `65/65` `nubia_kulubnarti`, `280/280` `steppe_altai`, and `SB604.SG`; the `190` non-AADR profiles—`184` Carrión et al. Cell 2026 Iberian genomes and `6` Tàrrega `ROQ*` Jewish genomes—enter the uniparental and pedigree graph sweep)
**Toolkit pin:** `Genetic Network Discovery` (`0637720`)

---

## 1. Motivation & Scope

Study 46 (`46_network_sweep`) completed the first `19`-panel cross-panel sweep (`6,088` historical profiles, `5,898` in `AADR 2M` = `17,390,253` pairs), uncovering two unannotated cross-border Iron Age Steppe bridges (`AKB001/NUR002/KSH001 × C4255.AG.SG` across `iron_age_kazakhstan × xinjiang`, and `C2042.AG × I6263.AG` across `xinjiang × xiongnu_mongolia`).

Subsequent regional studies and Norwich Jewish updates have expanded the immutable collection to **`22` main panels (`6,463` distinct historical profiles, `6,163` starts, `2,152` linked pairs, `4,755` intervals, `32` holds, `5,988` projected lineage placements)**:
- `maghreb_canaries` (`47` North African & Canary Islands Amazigh burials, `1` overlap `gun011.SG` with `jewish`),
- `nubia_kulubnarti` (`65` Medieval Christian Nubian burials from Kulubnarti, Sudan, `0` overlaps),
- `steppe_altai` (`280` Iron Age & Early Migration Eurasian Steppe, Altai & Tian Shan burials, `17` overlaps with `jewish`), and
- `SB604.SG` promoted as the `31`st medieval Jewish root in `jewish` alongside its BAM-recovered `YFull` `J-ZS4306` supplemental record.

Study 49 extends Study 46 across all `22` panels (`19,672,128` AADR pairwise comparisons) while incorporating Study 46's methodological upgrades directly into a single unified, leak-free pass:

### Part A — Complete 22-Panel Uniparental & Graph Sweep (`sweep_lineages.py`)
1. Enumerate all **disjoint cross-panel pairs** (zero panels in common, excluding the `32` reviewed holds) among all `6,463` people matching on exact or projected nested Y-DNA (`2,258` placed, including `SB604.SG` `J-ZS4306`) or mtDNA (`3,730` placed, including `107` projected Study 43 `PRJEB53564` BAM recoveries) within `180` years of minimum possible birth gap (using fallback calendar bounds for contextual `jewish` arms lacking `birth` records).
2. Output cross-panel lineage matrices (`outputs/lineage_panel_counts.tsv`), exact `<= 180 yr` Y/mt inventories (`outputs/lineage_exact_180yr.tsv`), graph/component statistics (`outputs/graph_summary.tsv`), and SHA-256 registry provenance (`outputs/registry_inputs.tsv`).

### Part B — Unified `6,273`-Person (`19.67M`-Pair) Autosomal Duplicate Guard, OOF SVD Screen & Nearest-Ancestry Stage-2 Validation (`scan_22panel.py`)
1. **Complete 22-autosome cross-panel duplicate-skeleton guard (`outputs/cross_panel_identity.tsv`):** Screen ALL `19,672,128` pairs across ALL `22` panels and ALL dates (`autosomes >= 20`, flagging `max <= 0.65` or `mean <= 0.58` with `>= 20/22 <= 0.65` as `hold`, and `max <= 0.68` or `mean <= 0.60` with `>= 19/22 <= 0.65` as `close_usable`).
2. **Out-of-fold 3-chromosome-fold rank-`25` symmetric SVD model + 25D mismatch embedding (`outputs/control_calibration.tsv`):**
   - Partition autosomes by $c \bmod 3 \in \{0, 1, 2\}$ in a single exact `22`-chromosome GEMM pass (`all` SNPs + `~250k` transversions), fit fold-held-out rank-`25` low-rank mismatch expectations with zero fold-$f$ leakage, calibrate MAD overdispersion against cross-panel background pairs, and measure built-in recovery across all scorable within-panel `merged.jsonl` positive controls (`~2,115` links).
   - Reconcile live autosomal OOF metrics directly onto every `<= 180 yr` exact cross-panel Y/mt match in `outputs/lineage_exact_180yr.tsv`.
3. **Uncapped multi-tier trigger capture (`outputs/cross_panel_triggers.tsv`):**
   - **Tier 1 (Primary autosomal):** `overlap_all >= 20,000`, `overlap_tv >= 4,000`, `oof_ratio_all <= 0.960`, `oof_ratio_tv <= 0.965`, `oof_z_all >= 5.0`, `oof_z_tv >= 2.5` (ALL contemporary `<= 250 yr`, plus top `50` diachronic across all `22` panels to catch archival date/GPS errors).
   - **Tier 2 (Relaxed contemporary cross-site):** `km >= 10`, `min_birth_gap <= 250 yr`, `oof_ratio_all <= 0.980`, `oof_z_all >= 5.0`, `oof_z_tv >= 2.5` across all `22` panels (directly capturing `4th–5th`-degree non-uniparental cross-panel links).
   - **Tier 3 (Lineage-prioritized):** ALL AADR-scorable exact dual-lineage (`Y + mt <= 180 yr`) pairs regardless of autosomal $Z$, plus ALL exact `<= 180 yr` Y or mt pairs with `oof_ratio_all <= 0.975`, `oof_z_all >= 3.5`, `oof_z_tv >= 2.0`.
   - **Tier 4 (Baseline anchor controls):** Force-include Stage 3's validated Kazakhstan–Russia seam bridge (`BSB002.AG × MJ-56.SG`) and Study 46's Steppe clan pairs (`AKB001/NUR002/KSH001/KSH003 × C4255.AG.SG` and `C2042.AG × I6263.AG`) to verify replication under the expanded `22`-panel 25D SVD peer pool.
   - **Dedicated `SB604.SG` cross-panel audit (`outputs/sb604_top_cross_panel.tsv`):** Record the top `25` closest disjoint cross-panel AADR pairs for `SB604.SG` across all `21` non-Jewish panels (separately listing top overall and top contemporary `<= 250 yr`), verifying whether `SB604.SG` has any cross-panel kinship lead.
4. **Stage-2 nearest-ancestry validation (`outputs/cross_panel_validated.tsv`, `outputs/cross_panel_tracts.tsv`, `outputs/cross_panel_loco.tsv`, `outputs/cross_panel_substitutions.tsv`, `outputs/cross_panel_trios.tsv`):**
   - Audit EVERY Tier 1–4 cross-site lead (`km >= 10`), EVERY new-panel within-site seam lead (`maghreb_canaries`, `nubia_kulubnarti`, `steppe_altai`, `SB604.SG`), EVERY exact dual-lineage pair, and EVERY lineage-prioritized lead — while recording (without redundantly re-scoring) the previously audited `km = 0` `carpathian_migration × jewish` split-panel cemetery pairs.
   - Use `30` nearest unrelated high-coverage non-minus peers in the `25`-dimensional SVD mismatch embedding (excluding known relatives of both endpoints and mutual peer relatives at `r < 0.94`) for:
     1. Ungated 4-way pHMM (`>= 8 cM`),
     2. `pedigree_model` (`all_c10`, `tv_c6`),
     3. `Genetic Kinship` pairwise degree ladder (`all`, `tv`),
     4. `6`-class substitution balance (genome-wide and inside tracts),
     5. `22`-chromosome LOCO jackknife and `15`-peer (`135`-interval) segment null tests for every candidate clearing `common_4way_longest >= 8.0 cM` or (`gk_all_llr >= 15.0` and `gk_tv_llr >= 8.0`) or `forced_anchor`,
     6. Unordered `152`-history pedigree-amplified trios pulling in `merged.jsonl` relatives of either endpoint for all novel surviving cross-panel biological leads.
5. **Novelty & Stage 3 gate:** Every surviving novel cross-panel biological lead is checked against duplicate-skeleton criteria, `AADR` `Family relations`, and source publications before claiming novelty. Any novel moderate-signal lead with public ENA/AWS S3 alignments is flagged for optional user-approved Stage 3 diploid validation rather than downloaded automatically.
