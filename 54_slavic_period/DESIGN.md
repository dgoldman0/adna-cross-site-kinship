# Study 54 — Pre-Registered Design: Migration Period & Early Medieval Slavic Horizon (`2025_Gretzinger_SlavicPeriod`)

## 1. Objective & Cohort Scope

Ingest and audit the public Poseidon `community-archive` `1240K` PLINK release **`2025_Gretzinger_SlavicPeriod`** (*Gretzinger et al. Nature 2025*, `n = 590`, `221–1553 CE`, Germany, Croatia, Poland, Ukraine, Latvia — `0` rows present in `AADR v66.p1`) through the decoupled `genetic-network-discovery/tools/experimental/` pipeline, screening both:
1. **Global cross-panel seam & duplicate audit** against all `8,173` harmonized profiles of the `27`-panel `genetic-networks` release (`7a520ab9...`), and
2. **Transversion-gated regional kinship screen** (`Adaptive Kinship 0.2.0` all-SNP + transversion-only replication, `4`-way `TV` pHMM, `6`-class substitution balance, `135`-interval unrelated-peer null calibration, and `22`-chromosome LOCO `Genetic Kinship`) tailored for an overwhelmingly `UDG = minus` (`585/590`) cohort.

## 2. Pre-Registered Guardrails (`UDG = minus` & Cross-Archive Protection)

1. **Checksum & metadata audit (`poseidon_to_roster.py`):** Verify all `POSEIDON.yml` `*ChkSum` MD5 digests, record package version, DOI, and SHA-256 in `outputs/inputs.tsv`, enforce `--min-snps 20000` (recording all `< 20k` exclusions in `outputs/excluded.tsv`), flag `UDG = minus` profiles (`tv_only_guard = 1`), inspect `.janno` calendar dates / Y / mt completeness, and check `.bib`/paper metadata where `.janno` is sparse.
2. **Strict genotype harmonization (`pack_panel.py`):** Harmonize PLINK `1240K` calls onto `v66.p1_2M_compatibility.aadr.patch.PUB.snp` (`1,243,531` SNPs, expected `~711.6k` matched) with `--het-policy reject` first (failing closed if diploid heterozygotes exist) and zero strand flips unless explicitly audited.
3. **Mandatory `22`-autosome duplicate-skeleton guard (`prescreen_global.py --query-bundle slavic_period --uniform-bundle-mask`):** Screen all `>= 20k`-SNP Gretzinger profiles against BOTH within-package peers AND all `8,173` profiles in the `27`-panel unified bundle on the uniform autosomal intersection (`~691k` SNPs). Any cross-archive duplicate (`median_ratio <= 0.65`, `n_le65 >= 18`) against an already-owned panel profile is excluded from any future standalone panel (matching Study 51's `MDH-342_MNT`/`BIR003`/`BIR007` protocol); any within-cohort duplicate is retained as an explicit `hold`.
4. **`UDG = minus` transversion discipline:** Because `585/590` libraries are untreated (`UDG = minus`), all kinship promotion and lead validation require:
   - `Z_tv >= 2.5` (primary `>= 3.0` for cross-site leads),
   - `stage2_validate.py` nearest-`30` peer pools restricted to `tv_only_guard = 0` (`UDG = half/plus`) peers (`--peer-exclude-col tv_only_guard=1`),
   - Transversion-supported localized IBD (`4`-way pHMM or `pedigree_model` TV `c6`), balanced `6`-class substitutions (all `4` TV classes depressed alongside `C/T` and `A/G`, rejecting `C/T + A/G`-only damage artifacts), `0/135` peer-null TV intervals, and `22/22` LOCO transversion `Genetic Kinship` support.
5. **Published-control & novelty check:** No within-cohort or cross-panel hit is reported as novel before checking: (a) duplicate-skeleton guard, (b) `.janno` `Relation_To` / `Relation_Degree` (`59` relations) and `Gretzinger et al. Nature 2025` supplementary kinship tables, and (c) existing `AADR` / `genetic-networks` `Family relations`.

## 3. Public-Data Boundary

Public Poseidon `community-archive`, `AADR v66.p1`, and `genetic-networks` release `7a520ab9...` inputs only. No private paths or personal genomes.
