# Study 57 Design — Topology-Partitioned Global Kinship Sweeps (`57_isolated_connected_sweeps`)

## 1. Objective & Phased Architecture

Across the `29`-panel `canonical-registry-v1` `genetic-networks` release (`0da4119fa5f4ff4be87548b70d832cfb356538c760dfa833c5f0f41da7e56ebd`, `9,247` distinct historical profiles, `2,776` unique measured link pairs across `5,431` segments, `35` reviewed identity holds, plus `3` evidence layers: `pan_mediterranean`, `steppe_danube`, `viking_seams`), `2,344` profiles (`25.3%`) belong to `540` connected family components (measured links plus `recorded`/`parent_child` pedigree arms, led by `405`- and `164`-person dynasties), while `6,903` profiles (`74.7%`, `6,902` on the harmonized genotype grid) are family-graph singletons (`family_degree == 0`).

In standard all-pairs `OOF-SVD` (`prescreen_global.py`), unmasked mega-pedigrees absorb low-rank SVD axes, and Study 53 (`53_network_sweep_27panel`) triaged cross-panel triggers only while omitting within-panel global-SVD leads, `slavic_period`, and `viking_scandinavia`. Using `select_cohort.py` (`cohort_schema: 1`) together with reference-basis Nyström OOF-SVD projection (`prescreen_global.py --basis-col` / `--basis-ids`), this study partitions the `29`-panel universe into three ordered phases:

1. **Phase 1 — Isolated-only sweep (`cohort_spec_isolated.json`, `family_singletons_only: true`, `n = 6,902` genotyped / `6,903` graph):**
   - Strips all `540` known family components (`2,344` individuals) out of both the duplicate guard and the `3`-fold rank-`25` OOF-SVD basis (`23.8M` unordered pairs).
   - Tests two questions: (a) whether removing giant cemetery pedigrees and evaluating both within-panel and cross-panel global-SVD residuals recovers genuine 3rd–5th-degree kinship among previously unconnected singletons, and (b) what classes of false positives, unannotated duplicates, bottleneck compressions, or `UDG = minus`/damage artifacts persist in the residual tail of a kin-stripped global panel.
2. **Phase 2 — Isolated vs. Connected bipartite sweep (`cohort_spec_partitioned.json`, `n = 9,240` genotyped / `9,247` graph):**
   - Fits the `3`-fold rank-`25` OOF-SVD eigenbasis strictly on `cohort_role=isolated` (or `isolated` + `1`-per-family quotient sensitivity) and projects all `2,344` connected profiles out-of-sample via Wigner-damped Nyström extension (`--basis-col cohort_role=isolated`).
   - Screens `isolated × connected` (`~16.1M` bipartite pairs) at both the **pairwise** level and the **orphan-to-component collective** level (aggregating correlated residuals across multiple members of an existing pedigree, plus exact `<= 180 yr` Y/mtDNA lineage attachment).
3. **Phase 3 (optional follow-up) — Connected vs. Connected cross-component sweep:**
   - Evaluates cross-component pairs among the `2,344` connected individuals (`~2.7M` pairs) on the same uncontaminated reference-projected manifold (pairwise + component-pair collective bridges, alongside an ablation against naive connected-only SVD fitting).

## 2. Pre-Registered Cohort Specifications

- **Source genotype bundle:** Synchronized via `select_cohort.py both --sync intersection` against the harmonized `29`-panel `6`-archive bundle (`AADR v66.p1 2M` + `2025_Schuetz_Sarmatians` + `2026_Golubinski_Maslomecz` + `2026_Ghalichi_IAEliteNomads` + `2026_Feldman_Oceania` + `2026_Sirak_Colombia` + `Carrión et al. Cell 2026`, `1,229,976` autosomal markers, `0` raw heterozygotes, `691,051`-SNP uniform overlap mask across all source bundles). Only `7` non-AADR Tàrrega `PRJEB107193` profiles (`ROQ2/3/4/5/7/12/13`, of which only `ROQ12` is isolated) lie outside the genotype grid.
- **Prior-control ledger (inside Phase 1 isolated set):** `25` existing reviewed identity `hold`s, `15` existing `pedigrees.jsonl` `lead` arms, and `1` existing `screen_segment` arm (`I3703.AG × I6567.AG`, kept arm-only due to legacy map conflict). All newly triggered pairs are explicitly cross-checked against: (1) `pedigrees.jsonl` holds/arms, (2) `AADR v66.p1` `Family relations` annotations, (3) `identity_audit.tsv` (`22`-autosome duplicate guard), and (4) source publications before any claim of novelty.

## 3. Screening, Triage & Stage-2 Validation Protocol

1. **Duplicate-skeleton guard & OOF-SVD (`prescreen_global.py`):**
   - Run with `--uniform-bundle-mask --rank 25 --max-ratio 0.975 --min-z 4.5 --min-z-tv 2.5 --min-ov-all 20000 --min-ov-tv 4000` (primary thresholds matching Study 53) plus a separate check of `identity_audit.tsv` (`hold`, `sparse_hold`, `review`) and relaxed checks on exact `<= 180 yr` dual-lineage (`Y + mt`) pairs.
   - Audit `calibration.tsv` (`med_z`, `mad_scale`) and compare `isolated`-only residuals directly against Study 53's full-panel OOF-SVD.
2. **Uniparental lineage sweep (`genetic-network-lineages --sweep`):**
   - Run standalone on the extracted `cohort_spec_isolated` graph (`lineages.jsonl` + `projection.jsonl`, `--exact-only --max-gap 180`), indexing all exact `<= 180 yr` `Y`, `mt`, and dual (`Y + mt`) matches among isolated individuals and cross-joining them with autosomal OOF-SVD ratios and Z-scores.
3. **Stage-2 deep audit (`stage2_validate.py`) + local-peer ancestry-drift guardrail:**
   - Validate all prioritized novel primary triggers (non-hold, non-diachronic/plausible calendar gap or cross-panel/within-panel discoveries) with ungated `4`-way (`fwd/rev × all/tv`) pHMM (`min_cm = 8.0`), `6`-class substitution balance, `30` nearest unrelated non-minus peers (`15`-peer `135`-interval null calibration), `pedigree_model`, and `22`-chromosome LOCO `Genetic Kinship`.
   - Enforce the `peers.tsv` ancestry-drift audit on every candidate with `> 0 cM` `4`-way IBD or bottlenecked/endogamous origin: inspect `peers.tsv` site/country composition and `genome_sub_median`, and re-run against an ancestry-matched regional peer bundle (`--peer-min-ratio 0.93–0.95`) whenever global peers drop local neighbors or shift `genome_sub_median` off `~1.00`.
   - Enforce `UDG = minus` / damage (`_d`, `_pmd`, `tv_only_guard = 1`) transversion gating: no promotion without balanced `6`-class substitution ratios and `0/135`-null `4`-way TV support.
   - Emit purely descriptive diagnostic tables; promote validated links to a portable `role: evidence` layer only after explicit human-readable audit of identity, chronology, local peers, and prior literature.
