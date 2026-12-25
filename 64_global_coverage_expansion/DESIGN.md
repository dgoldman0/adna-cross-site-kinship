# Study 64 — Pre-Registered Master Design: Global Underrepresented-Region Coverage Expansion (`64_global_coverage_expansion`)

Pre-registered before genotype extraction or scoring in `64_global_coverage_expansion/`.

## 1. Objective & Phased Architecture

Close the largest geographic blind spots in the `32`-panel `genetic-networks` release (`c78b7e05...`, `11,510` historical profiles, `73.9%` European) across four waves of clean standalone `canonical-registry-v1` `main` panels (`schema: 1`, `build: "GRCh37"`, `min_cm: "4"`, `map_id: "grch37_1240k_std"`), followed by one unified topology-partitioned global sweep and deep Stage-2/trio/Stage-3 verification layer (`role: evidence`):

| Wave | Subfolder | Panel Name | Source & Target Scope | Approx. Unowned `>= 20k` |
|---|---|---|---|---:|
| **Wave 1A** | `01_mainland_se_asia/` | `mainland_se_asia` | `AADR v66.p1`: Thailand, Vietnam, Laos, Cambodia, Malaysia, Myanmar | `~61` |
| **Wave 1B** | `02_oceania_australia_ext/` | `oceania_australia_ext` | `AADR v66.p1`: unowned Oceania, ISEA & Australia (early Guam Naton Beach, Vanuatu, Indonesia/Moluccas, Australia, Tonga, Taiwan, Palau, PNG) | `~63` |
| **Wave 1C** | `03_sub_saharan_africa/` | `sub_saharan_africa` | `AADR v66.p1`: unowned Sub-Saharan Africa (Pre-0 CE Kenya/Tanzania/Ethiopia/Uganda, South Africa, Malawi, Botswana, Zambia, Cameroon, DRC, St. Helena) | `~75` |
| **Wave 1D** | `04_south_caucasus/` | `south_caucasus` | Poseidon `community-archive` `2025_SkourtaniotiJia_SCaucasus` (`n = 232`) + unowned `AADR v66.p1` Georgia, Azerbaijan & Armenia (deduplicated jointly) | `~330` |
| **Wave 2A** | `05_east_asia_tibet_sw/` | `east_asia_tibet_sw` | `AADR v66.p1`: Tibetan Plateau (Tibet/Qinghai) & SW/South China (Yunnan, Guangxi, Fujian, Sichuan, Guizhou, Guangdong, Hainan) | `~342` |
| **Wave 2B** | `06_east_asia_plains_ne_jp_kr/` | `east_asia_plains_ne_jp_kr` | `AADR v66.p1`: Central Plains / Yellow River / Shandong / Loess / NE China / Amur / Inner Mongolia + Japan + Republic of Korea | `~357` |
| **Wave 3** | `07_south_asia_himalayas/` | `south_asia_himalayas` | `AADR v66.p1`: Pakistan (Swat Valley `123`), Nepal (Upper Mustang/Manang `39`), India (Roopkund/Ladakh/Rakhigarhi/Andaman `45`) | `~207` |
| **Wave 4A** | `08_siberia_far_east/` | `siberia_far_east` | `AADR v66.p1`: Russia `lon >= 60°E` (Trans-Urals/Sintashta, Omsk, Altai BA/Neo, Minusinsk, Cis-Baikal, Yakutia, Russian Far East) | `~548` |
| **Wave 4B** | `09_central_asia_bmac_steppe/` | `central_asia_bmac_steppe` | `AADR v66.p1`: unowned Turkmenistan, Uzbekistan, Tajikistan, Afghanistan (BMAC/Pre-BA) + unowned Mongolia, Kazakhstan, Kyrgyzstan, Xinjiang (BA & Medieval Steppe) | `~390` |
| **Wave 5** | `10_unified_deep_sweep/` | `global_expansion_evidence` (`role: evidence`) | Unified topology-partitioned OOF-SVD sweep across all `~13,500+` canonical profiles + local-peer Stage-2 `4`-way pHMM, unordered trios, and targeted Stage-3 checks on all Wave 1–4 parked `lead` arms and cross-panel seams | All parked leads + new seams |

## 2. Non-Negotiable Surface-Pass Guardrails (Waves 1–4)

Every `main` panel in Waves 1–4 enforces the full identity, polarity, and false-link hygiene floor before registration in `genetic-networks`, while deferring expensive Stage-2/3 deep dives to Wave 5:

1. **Exact Genotype Grid & Provenance (`inputs.tsv`):**
   - All AADR cohorts stream read-only from public `AADR v66.p1` (`doi:10.7910/DVN/FFIDCW`; `2M.geno.zst`, `v66.p1_2M_compatibility.aadr.patch.PUB.{ind,snp}`, `v66.p1_1240K.aadr.PUB.anno`) onto the exact `1,243,531`-SNP `2M_compatibility` grid (`snp_sha256 = 8ded7425997160914c2f9b6e31350a6c1d9a6b9467daaca06fb66043f9a406d0`) with `het_profiles == 0`.
   - Poseidon packages (`2025_SkourtaniotiJia_SCaucasus`) ingest via `poseidon_to_roster.py` → `pack_panel.py --het-policy reject` onto the identical `snp_sha256`, verifying `POSEIDON.yml` MD5s, A1/A2 strand polarity, and `0` heterozygotes.
2. **Pre-Duplicate Cohort Filter & Calendar-Bound Repair:**
   - Include `Pass`, `PROVISIONAL_PASS`, and `MERGE_PASS` non-damage-restricted (`not _d`) ancient (`Date mean BP > 0`) profiles with `>= 20,000` autosomal `1240K` SNPs, strictly disjoint from all profiles already owned in `genetic-networks/current` (`c78b7e05...`) and all prior Study 64 substudies (by both `genetic_id` and `master_id`).
   - Collapse multiple passing libraries sharing a `Master ID` to one primary pseudo-haploid representative (`non-diploid > Pass > PROVISIONAL_PASS > MERGE_PASS > UDG-treated >= 100k > max snps_1240k`), logging dropped replicates in `outputs/excluded.tsv`.
   - Audit every calendar range for `early <= late` and `BCE`/`CE` typos.
3. **Mandatory Independent `22`-Autosome Duplicate-Skeleton Guard (`prescreen_global.py --identity-only`):**
   - Screen every substudy's candidate bundle against BOTH itself AND the entire live `11,503`-profile `32`-panel bundle (plus all earlier Study 64 bundles).
   - Drop any confirmed cross-panel duplicate (`status == "hold"` or `median_ratio <= 0.65` with `n_le65 >= 18`) into `outputs/excluded.tsv` and `outputs/identity.tsv` so zero unreviewed duplicate skeletons ever enter `main`.
   - Collapse any confirmed within-cohort duplicate cluster (same-sex, `median_ratio <= 0.65` and `n_le65 >= 18`) to its highest-quality representative, logging replicate `mt`/`Y` discordances in `outputs/duplicate_clusters.tsv` and `qc_flags`.
4. **Paired `main` + Pure `tv_only` `Adaptive Kinship` Screens & Coarse-Leaf Audit:**
   - Run BOTH all-SNP (`main`) and strict transversion-only (`tv_only`) `Adaptive Kinship` screens (`cross_fit`, `regional_fit`, `20`-seed forward/reverse stability, `window_audit`) alongside geographically/genetically proximate `UDG`-treated anchors from the live bundle.
   - Audit per-site median adjusted mismatch ratios (`outputs/within_site_baselines.tsv`) for every cemetery with `>= 5` focal individuals; flag any site with `median_ratio_all < 0.990` as `compressed_lt_099 = 1`.
5. **Conservative Surface-Pass Promotion Policy (Zero Unverified Cross-Site/Cross-Panel Links in `panel.jsonl`):**
   - **Auto-promoted `panel.jsonl` `link` (Tier 1, `main`):** Strictly **within-site (`geo == "within_site"`)** pairs passing `trigger == 1`, `joint == 1`, `votes_fwd == votes_rev >= 11`, `window_fwd == window_rev`, `all_observed < all_expected`, `tv_observed < tv_expected`, `both_alleles_excess == 1`, `date_gap_yr <= 100`. If the site is flagged `compressed_lt_099 == 1`, additionally require `tv_only` reproducible confirmation (`tv_only` `reproducible == 1`, `tv_observed < tv_expected`, `both_alleles_excess == 1`) before auto-promotion; otherwise park as a `lead` arm.
   - **Auto-promoted `panel.jsonl` `link` (Tier 2, `tv_only` quarantine rescue):** Strictly **within-site** pairs where `main` quarantined (rather than rejected) or dropped the pair under fold-variance / `UDG = minus` noise, AND `tv_only` passes `reproducible == 1`, `both_alleles_excess == 1`, `tv_observed < tv_expected`, and `date_gap_yr <= 100` (provided the site is not `tv_only`-compressed `< 0.990`).
   - **Strictly parked for Wave 5 (NEVER auto-promoted to `panel.jsonl` in Waves 1–4):**
     - All **cross-site (`geo == "cross_site"`)** triggers, reproducible windows, or relaxed leads.
     - All **date-gap (`> 100 yr`)** within-site triggers (possible freshwater reservoir effect or archive date error).
     - All **compressed-site** unconfirmed hits and **sub-`12 cM`** genome-wide triggers (`trigger == 1` without a qualifying `12 cM` segment).
     - Every parked focal-focal pair is emitted as a **`lead` arm** in `outputs/evidence.jsonl` (bound to `panel.digest`, adding zero segments to `merged.jsonl`) and logged in `outputs/distant_leads.tsv` (`role: context`) with its exact `queue_reason`.
     - Every cross-panel anchor/prescreen candidate is logged in `outputs/seam_leads.tsv` (`role: context`) for Wave 5.
   - **AADR `Family relations` controls:** Any unlinked AADR-annotated relative pair that triggers on `main` or `tv_only` receives a `recorded` arm in `outputs/evidence.jsonl`.
6. **Monotonic Tree Extension & Standalone Verification:**
   - Each panel chains monotonic `outputs/trees.tsv` (`Yleaf YFull 14` + `PhyloTree RSRS 17.2`) and passes `common/verify_surface_panel.py` (exact `Panel.read` round-trip, zero cross-site links in `panel.jsonl`, zero duplicate IDs, digest-pinned `evidence.jsonl`, monotonic tree checks).

## 3. Integration & Wave 5 Deep Pass Plan

- **Integration:** After Waves 1–4 complete and pass local verification + Git commits in `adna-cross-site-kinship`, register the clean `main` panels (plus `pedigrees.jsonl` and `distant_leads.tsv`/`seam_leads.tsv` context tables) into `genetic-networks` (`sources.tsv`, `maps.tsv`, `regional_sources.py`, `regional_lineages.py`, regenerated `regional_annotations.tsv`, cumulative `trees.tsv`) and verify with `catalog.py --check`, `verify.py`, and `unittest`.
- **Wave 5 (`10_unified_deep_sweep/`):** Build the unified `~13,500+`-profile topology-partitioned bundle, run kin-free reference-basis OOF-SVD (`prescreen_global.py --basis-col cohort_role=isolated`), validate all Wave 1–4 parked `lead` arms and cross-panel seams via sharded local-peer Stage-2 `4`-way pHMM (`0/135`-null all + TV tracts, `6`-class substitution balance, `peers.tsv` regional drift audit) + unordered `152`-history trios (plus targeted Stage-3 diploid checks where warranted), and export one `canonical-registry-v1` `role: evidence` layer (`global_expansion_evidence`).

## 4. Public-Data Boundary

Strictly public `AADR v66.p1`, Poseidon `community-archive`, and public `genetic-networks` inputs only. No private local paths or personal genomes in committed code or tables.
