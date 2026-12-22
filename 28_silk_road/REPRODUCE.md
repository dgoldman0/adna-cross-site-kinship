# Reproducing Study 28 (`28_silk_road/`)

The original within-site studies and five-panel comparison read public `AADR v66.p1` files (`doi:10.7910/DVN/FFIDCW`), pinned `03_adaptive_kinship` code, pinned `genetic-network-discovery` (`9918977b19a82bdccd97ec60a1e3246dcb81660a`), and the pinned `837`-person archived registry release (`d59993f6d77ef741a91fb700c0747d34860d5278f9ede1f77550eba7f4d290c5`) read-only with zero sequencing downloads.

## 1. Offline verification (tracked tables only)

Run from `28_silk_road/` using Python 3.10+:

```sh
python3 -B verify.py --builder ../../genetic-network-discovery
python3 -B xinjiang/verify.py --builder ../../genetic-network-discovery
```

Omit `--builder` to run purely with the Python standard library (skipping `genetic_network.model.Panel` re-parse while still checking all JSON/TSV schemas, SHA-256 digests, control counts, follow-up invariants, and cross-table invariants).

## 2. Full replay from public `AADR v66.p1`

Set `AADR` to a directory containing `v66.p1_1240K.aadr.PUB.anno`, `v66.p1_2M_compatibility.aadr.patch.PUB.ind`, `v66.p1_2M_compatibility.aadr.patch.PUB.snp`, and `2M.geno.zst` matching the SHA-256 digests in [`outputs/inputs.tsv`](outputs/inputs.tsv). Set `DISCOVERY` and `REGISTRY` to sibling checkouts of `genetic-network-discovery` and `genetic-networks`, and `REFS` to a directory containing YFull 14 (`y.json`) and PhyloTree RSRS 17.2 (`mt.xml`).

```sh
# --- Substudies 28A (Dulan) & 28B (Hetian) ---

# 1. Freeze rosters, exclusions, recorded AADR controls, and archive checksums
python3 -B cohort.py --archive "$AADR"

# 2. Run 22-autosome identity audit, multi-reference 03_adaptive_kinship + 20-seed stability,
#    31-model pedigree_model simulations, and 70-model genetic_kinship.fit_trio (~55 s at 12 workers)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B score.py --archive "$AADR" --builder "$DISCOVERY" --workers 12

# 3. Run per-chromosome transversion/both-allele audit, Hetian background rank check,
#    and validated Dulan panel.jsonl export (~17 s)
OPENBLAS_NUM_THREADS=1 \
  python3 -B audit_and_export.py --archive "$AADR" --builder "$DISCOVERY"

# 4. Run deep follow-up robustness suite: 22-chr LOCO jackknife, multi-reference &
#    ancestry-matched sensitivity, 6-class substitution audit, stability with a scheduling replay,
#    and un-gated Stage-2 pHMM for Hetian C388 x C392 (~65 s at 12 workers)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B followup.py --archive "$AADR" --builder "$DISCOVERY" --workers 12

# --- Substudy 28C (Full Xinjiang, n = 153, 38 sites) ---

# 5. Freeze Xinjiang roster, exclusions, controls, and archive checksums
python3 -B xinjiang/cohort.py --archive "$AADR"

# 6. Run identity audit, 3 era-stratified adaptive + stability with a scheduling replay fits,
#    single-allele IBD spans, hub-centered 70-model trios, and panel export (~85 s at 12 workers)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -B xinjiang/score.py --archive "$AADR" --builder "$DISCOVERY" --workers 12

# 7. Run era-stratified cross-site, trio third-edge, and unordered 0.2.1 distant-trio audits (~40 s)
OPENBLAS_NUM_THREADS=1 \
  python3 -B xinjiang/audit.py --archive "$AADR" --builder "$DISCOVERY"
OPENBLAS_NUM_THREADS=1 \
  python3 -B xinjiang/distant_trios.py --archive "$AADR" --builder "$DISCOVERY"

# 7b. (Optional) Replay Kumar et al. (2022) Supplementary Tables S1/S2 cross-check (~1 s)
#     Supply science.abk1534_tables_s1_to_s16.zip from doi:10.1126/science.abk1534
python3 -B xinjiang/publication_crosscheck.py --supplement "$KUMAR_SUPP_ZIP"

# --- Shared Discovery lineage comparison & offline verification ---

# 8. Run Discovery uniparental lineage & date comparison for Dulan, Hetian, and Xinjiang (~2 s)
python3 -B lineages.py --registry "$REGISTRY" --builder "$DISCOVERY" --refs "$REFS"

# 9. Verify all Study 28 outputs (28A, 28B, and 28C)
python3 -B verify.py --builder "$DISCOVERY"
```

## Corrected calendar and seven-panel comparison

The corrected calendar uses the `genetic_network` package in Discovery
9d142de. The package is identical at 9918977 and 9d142de.
The lineage commands resolve the exact archives under `releases/` and
check their manifests. In the original five-panel input list the hashes
matched 7cc79ffb although the label named d59993f6. The two releases
differ in source and release metadata. Their people, links, birth records
and projected calls agree. The corrected five-panel run uses d59993f6
as registered. Keep the original 103 autosomal scores at revision e2787ea
separate from this replay. From the study directory, with Discovery
9d142de and the archived seven-panel release dcf30796, run

```sh
python3 -B cross_panel_targets.py --registry "$REGISTRY" --builder "$DISCOVERY"
python3 -B cross_panel_check.py --archive "$AADR" --builder "$DISCOVERY" --targets outputs/cross_panel_targets.tsv
python3 -B cross_panel_targets.py --registry "$REGISTRY" --builder "$DISCOVERY" --check
python3 -BS verify.py --builder "$DISCOVERY"
```

The complete 107-pair comparison took 38 seconds with one numerical thread.
