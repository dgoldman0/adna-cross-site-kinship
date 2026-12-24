# Study 53 — Pre-Registered Design: Full 27-Panel Cross-Panel Network Sweep (`53_network_sweep_27panel`)

## 1. Objective & Scope

Following the `22 -> 27`-panel `genetic-networks` release (`7a520ab9a9f1c345d311d385ad904527ffd23996985d00abd31d7f679e9ccb1e`, `8,180` distinct historical profiles across `27` primary panels, `34` reviewed identity holds, `7,865` projected lineage placements including `80` audited Poseidon/Tàrrega Y-DNA crosswalk placements, and the standalone Study 52 `alternatives/levant_modern.jsonl` panel), this study executes the complete post-merge cross-panel sweep using the decoupled toolkit pipeline (`genetic-network-discovery/tools/experimental/`).

Five primary panels (`+1,717` profiles) and two lineage expansions have entered the union since Study 49 (`22` panels, `6,463` profiles):
1. `oceania_isea` (`182`: `61` Poseidon `2026_Feldman_Oceania` + `121` `AADR v66.p1`),
2. `americas` (`1,223`: `212` Poseidon `2026_Sirak_Colombia` + `1,011` `AADR v66.p1`),
3. `sarmatian_wielbark` (`192`: `155` Poseidon `2025_Schuetz_Sarmatians` + `37` Poseidon `2026_Golubinski_Maslomecz`),
4. `kazakh_elite_nomads` (`43`: Poseidon `2026_Ghalichi_IAEliteNomads`),
5. `swahili_coast` (`76`: `AADR v66.p1` post-0 CE Kenya/Tanzania),
plus Tàrrega `ROQ12` (`jewish`), direct BAM YFull `E-FGC56002*` on `SB676.SG`, and the `+264` newly projected non-AADR/Poseidon Y-DNA placements (`+184` exact + `+80` crosswalked).

## 2. Pre-Registered Pipeline & Thresholds

### Part A — Full 27-Panel Graph & Projected Uniparental Lineage Sweep
- Enumerate all disjoint cross-panel (`panels_a ∩ panels_b = ∅`) non-held pairs with minimum possible birth gap `<= 180 yr` across all `7,865` projected placements (`3,031` Y on `Yleaf YFull 14` = `2,951` exact + `80` crosswalked; `4,834` mt on `PhyloTree RSRS 17.2`).
- Record exact matches, nested (ancestor–descendant) matches, dual-exact (`Y + mt`) matches, crosswalked-Y matches (preserving raw `*(x...)` negative exclusions for audit), supplemental BAM-recovered matches, and new-panel involvement.

### Part B — Unified Multi-Archive Autosomal Duplicate Guard, Global OOF-SVD Pre-Screen & Stage-2 Audit
- Assemble a single harmonized `1,243,531`-SNP (`v66.p1_2M_compatibility.aadr.patch.PUB.snp`) packed `Adaptive Kinship` bundle via `tools/experimental/pack_panel.py` and `merge_panels.py` covering all `AADR v66.p1` profiles plus all five cached public Poseidon / Cell non-AADR releases (`2025_Schuetz_Sarmatians`, `2026_Golubinski_Maslomecz`, `2026_Ghalichi_IAEliteNomads`, `2026_Feldman_Oceania`, `2026_Sirak_Colombia`, and `Carrión et al. Cell 2026` — up to `8,173 / 8,180` = `99.9%` of the merged graph; only the `7` Tàrrega `PRJEB107193` profiles + `ROQ12` reside outside this public genotype grid and were audited separately).
- Run `tools/experimental/prescreen_global.py` (`--rank 25`, `--uniform-bundle-mask --no-uniform-svd` if mixed-density SNP intersection >= `300,000` autosomes, else uniform mask across all `AADR + Poseidon` 1240K/2M grids — logged explicitly in `outputs/bundle_manifest.tsv`):
  - **22-autosome duplicate-skeleton guard:** flag any cross-panel pair with `observed_chroms >= 18`, `median_ratio <= 0.65` (`hold` when `n_le65 >= 18`), or `median_ratio <= 0.72` (`review`).
  - **Built-in calibration:** measure recovery of all scorable within-panel `merged.jsonl` links at primary (`r <= 0.96, z >= 5.0, z_tv >= 2.5`) and relaxed (`r <= 0.97, z >= 4.0, z_tv >= 2.0`) cutoffs.
  - **Cross-panel trigger triage:** classify all cross-panel triggers (`ov_all >= 20,000`, `ov_tv >= 5,000`, `r <= 0.97, z >= 4.5, z_tv >= 2.5` or relaxed `r <= 0.96, z >= 4.0, z_tv >= 2.0` for new panels) into:
    - Tier 1: known `km = 0` split-panel cemetery seams (`carpathian_migration × jewish`, `Winterbourne Kingston`, `Tarquinia`, `Oylum Höyük`, etc.) — logged and excluded from redundant Stage-2 re-scoring.
    - Tier 2: all new cross-panel autosomal triggers involving any of the 5 new panels (`oceania_isea`, `americas`, `sarmatian_wielbark`, `kazakh_elite_nomads`, `swahili_coast`) or non-AADR profiles (`Carrión` + Poseidon).
    - Tier 3: positive benchmark cross-panel anchors from Studies 46/48/49/51 (`BSB002 × MJ-56`, `BRE024 × I0562`, `BRE025 × I0563`, `BRE027 × I0562`, `C2042 × I6263`, `AKB001 × C4255`, `KDS-138_MNT × CGG_2_021922.SG`, `I19121 × I33844`) for replication check under the `8,173`-profile embedding.
    - Tier 4: all newly surfaced `<= 180 yr` dual-exact (`Y + mt`) cross-panel lineage matches and top crosswalked-Y contemporary matches (`ov_all >= 10,000`), plus the top-`10` `swahili_coast × outside` diagnostic tail (`<= 300 yr` gap).
- Run `tools/experimental/stage2_validate.py` (`--peer-k 30 --peer-exclude-col tv_only_guard=1 --null-peers 15 --with-pedigree-model --with-genetic-kinship --loco`) with all known `merged.jsonl` linked pairs and `34` held pairs passed via `--exclude-pairs`.

## 3. Public-Data Boundary & Epistemic Rules

- Strictly public inputs (`genetic-networks` release `7a520ab9...`, `AADR v66.p1`, Poseidon community/minotaur archives, `Carrión et al. Cell 2026`). Zero private paths or personal genomes.
- No cross-panel lead is claimed as novel before checking: (1) 22-autosome duplicate-skeleton guard + metadata/skeletal codes, (2) `AADR`/Poseidon `Family relations`, (3) source papers and prior Studies 46/48/49/51, and (4) `6`-class substitution balance, `0/135` peer-null intervals, and `22/22` LOCO transversion support.
