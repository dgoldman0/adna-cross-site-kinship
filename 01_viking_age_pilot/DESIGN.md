# Pilot 1 Initial Design & Calibration Specification: Viking-Age North Sea, Baltic & North Atlantic Cross-Site Kinship Screen (`01_viking_age_pilot`)

> **Calibration provenance:** Sections 1–5 preserve the initial exploratory pilot design written before Stage 2 calibration; Section 6 documents every deviation introduced during iterative calibration on this cohort (so all final parameters are treated as calibrated in-sample rather than prospectively pre-registered).

## 1. Scientific Question & Motivation

Can a low-coverage-tolerant, ancestry-immune cross-site pairwise screen—combining cross-site raw `p0` screening, strict transversion replication, and a 2-state pseudo-haploid IBD1 Hidden Markov Model (HMM)—reliably recover known Viking-Age cross-site relatives and uncover previously unreported cross-site or cross-laboratory biological relatives (2nd–4th degree, especially involving genomes below the `~600k`-SNP `ancIBD` quality floor or spanning independent publications)?

## 2. Pre-Registered Cohort Selection (`AADR v66.p1`, Zero Downloads)

- **Source archive:** Public `AADR v66.p1` `2M` (`1,145,078` autosomal SNPs; `v66.p1_1240K.aadr.PUB.anno`).
- **Temporal & geographic window:** Mean calibrated/contextual date `600–1250 CE` (`Date mean BP` in `[700, 1350]`), restricted to Europe & North Atlantic (`-60.0 <= Longitude <= 60.0` to exclude Far Eastern Siberia/Chukotka while retaining Greenland and Iceland).
- **Inclusion rule:**
  1. All `600–1250 CE` individuals from core Nordic, North Atlantic, and Baltic/Irish Viking-horizon regions (`Sweden`, `Denmark`, `Norway`, `Iceland`, `Greenland`, `Faroe Islands`, `Estonia`, `Ireland`, `Finland`, `Latvia`, `Lithuania`), **plus**
  2. Contemporaneous North Sea / Baltic / Rus / Norman-Italy individuals (`United Kingdom`, `Poland`, `Germany`, `Netherlands`, `Russia` with `Lon <= 60`, `Ukraine`, `Italy`) belonging to Viking-horizon, Anglo-Saxon, Early Medieval Polish, or Medieval UK/North-Sea publications (`Margaryan 2020`, `McColl 2025`, `Gretzinger 2022`, `Stolarek 2023`, `Hui 2024`, `Ebenesersdóttir 2018`, `Krzewińska 2018`, `Rodríguez-Varela 2023`, `Barrie 2024`, `Peltola 2023`, `Schiffels 2016`, `Saag 2019`, `Martiniano 2016`), excluding non-Viking Italian burials.
- **Coverage floor (deliberately inclusive):** `>= 15,000` autosomal SNPs hit on the `1240K` target set (`~0.013×` effective coverage), retaining the large `15k–600k` SNP tail skipped by standard phased `ancIBD` (`>= 600k`).
- **Deduplication & built-in self controls:** Group by `Individual ID` (`Master ID`). Retain the highest-SNP row per unique individual for the primary cross-site screen, and retain up to `10` paired multi-library duplicates (`.AG`/`.TW` vs. `.SG`) in a separate self-control verification table to audit capture-versus-shotgun mismatch calibration directly.

## 3. Confounders & Pre-Registered Guards

1. **Non-UDG cytosine deamination (`> 50%` `ds.minus`/`ss.minus` libraries):** Every candidate pair must replicate cleanly on strict **transversions only** (`~220k` autosomal TV SNPs; `p0_tv` and `HMM_TV`). Any transition-only hit is disqualified as damage/batch artifact.
2. **Population drift, ROH, and ancestry outliers (e.g., Greenlandic Norse, Sámi/Uralic, isolated islanders):** Raw genome-wide `p0` drops uniformly across all `22` chromosomes when two unrelated individuals share low heterozygosity or high genetic drift. Every candidate pair is therefore evaluated by:
   - **Self-normalized chromosome ratio (`p0_self_ratio`):** Genome-wide `p0` divided by the pair's own upper-half (`60th–90th` percentile) chromosome median `p0_chr_hi`, cancelling uniform drift/ancestry shifts.
   - **2-state pseudo-haploid IBD1 HMM (`state 0`: `p_emit = p0_bg_pair`, `state 1`: `p_emit = 0.5 * p0_bg_pair`)** calibrated on the pair's own non-IBD background mismatch rate `p0_bg_pair` (the upper-quartile window median, clamped to `[0.18, 0.34]`) with genetic-map transition rate (`1/50 cM` entry / exit scaled by `GRCh37` `cM` distances from `2M.snp`). True 2nd–4th-degree relatives produce discrete multi-`10 cM` tracts (`max_tract >= 20 cM`, `total_ibd >= 80 cM`, high `LLR_all` AND `LLR_tv`) while leaving the non-IBD chromosomes at `p0 ≈ 1.0 × p0_bg_pair`.
3. **Cross-study duplicate skeletons (re-published under different IDs):** Any pair showing `p0_ratio < 0.62`, `IBD1_frac > 0.85` across all `22` chromosomes with zero clear `IBD0` chromosomes (`min_chr_p0_ratio` and `max_chr_p0_ratio` both near `0.50`), matching sex/mtDNA/Y-DNA, and matching site/region is flagged as a **probable re-sequenced duplicate skeleton** rather than a biological relative.
4. **Geographic site separation (`cross_site` definition):**
   - `within_site`: identical normalized locality OR Haversine distance `< 10 km`.
   - `regional_cross_site`: `10–150 km` apart (distinct archaeological sites in the same region).
   - `long_range_cross_site`: `>= 150 km` apart (or different modern countries at `>= 50 km`).
   - `cross_study`: pair drawn from two distinct `First publication` entries.
5. **Pairwise overlap reliability:** Require `n_ov_all >= 5,000` and `n_ov_tv >= 1,000` jointly called SNPs for primary candidate discovery (and log `n_ov_tv` explicitly for every candidate).

## 4. Pre-Registered Validation Gates

- **Gate 1 (Capture/shotgun & self-duplicate calibration):** Paired `.AG`/`.TW` × `.SG` replicates of identical individuals yield `p0_all / p0_med` near `0.50` (`0.46–0.56`) and `p0_tv / p0_tv_med` near `0.50` across all `22` chromosomes (`IBD1_frac > 0.90`).
- **Gate 2 (Known-relative positive-control recall):** Blindly recover `>= 90%` of `AADR`-annotated 1st–2nd-degree relatives (`Family relations` col 31) with `>= 5,000` overlapping SNPs, including known published Viking cross-site controls (`Margaryan 2020` Oxford × Denmark `VK144` / `VK279` or equivalent cross-site pair, and Salme boat-burial kin).
- **Gate 3 (Empirical negative-control FPR):** Evaluate `200` randomly drawn distant cross-country pairs (`>= 1,000 km` apart, random pairing) through the exact same `all-SNP + TV` pseudo-haploid IBD1 HMM to measure empirical null distributions of `LLR_all`, `LLR_tv`, `total_ibd_cm`, and `max_tract_cm`, verifying clean separation (`FPR <= 1%` at the discovery threshold).
- **Gate 4 (Novelty verification):** Every cross-site hit clearing Stage 2 discovery thresholds (`total_ibd_all >= 120 cM` AND `total_ibd_tv >= 80 cM` AND `LLR_tv >= 15`, OR `p0_tv_norm <= 0.88` with `>= 2` discrete `>= 20 cM` TV-confirmed tracts) is audited against `AADR` `Family relations`, duplicate-skeleton signatures, and published kinship tables (`Margaryan 2020`, `Gretzinger 2022`, `Krzewińska 2018`, `Rodríguez-Varela 2023`, `McColl 2025`, `Ebenesersdóttir 2018`, `Stolarek 2023`, `Hui 2024`) to classify each pair strictly as: `DUPLICATE_SKELETON`, `KNOWN_PUBLISHED`, or `NOVEL_CANDIDATE`.

## 5. Stage 3 Follow-Up Criterion (Raw BAM Confirmation)

Stage 3 (downloading raw ENA BAMs for full `GLIMPSE2` + unphased GP-Cotterman HMM + cross-site `READv2`/`KIN` + `chrX`) will be proposed to the user **only if** Stage 2 surfaces high-confidence `NOVEL_CANDIDATE` cross-site pairs (especially involving `< 600k`-SNP or cross-study genomes) whose raw BAM download volume and compute cost are verified upfront.

## 6. Post-Design Calibration Deviations Implemented in the Final Stage 2 Engine

During pilot calibration on the Viking-Age cohort, five elements of [`stage2_cross_site_p0_and_phmm_screen.py`](stage2_cross_site_p0_and_phmm_screen.py) were revised from Sections 2–4 above:

1. **Polymorphic SNP filtering:** Filtered the `1,229,976` MHC/8p23-masked autosomal manifest SNPs to `n_call >= 50` and heterozygosity $H_s \ge 0.02$, retaining `756,691` SNPs (`158,179` transversions rather than `~220k`).
2. **State-1 IBD1 emission:** Corrected the pseudo-haploid IBD1 mismatch emission from `0.5 * e0` (IBD2) to the theoretical single-read IBD1 value `0.75 * e0`, paired with per-pair greedy thinning (`>= 0.035 cM`) and `<= 2.0 cM` posterior stitching.
3. **Overlap floor & screening threshold:** Lowered the pairwise overlap floor to `>= 3,000` shared SNPs and `>= 600` transversions (`535,547` tested cross-site pairs), applying screening cutoff $Z_{\mathrm{all}} \ge 4.43$ (one-sided $p = 4.7 \times 10^{-6}$; exact one-sided Bonferroni for `535,547` tests is $Z = 5.21$) with $Z_{\mathrm{tv}} \ge 2.0$, genome-wide allele-sharing sign checks, and exclusion of damage-restricted `_d` libraries.
4. **Tier 1 / Tier 2 partitioning:** Replaced the fixed `120 cM / LLR_tv >= 15` gate with a three-branch HMM Tier 1 criterion (primary branch: `ibd_cm_all >= 80`, `ibd_cm_tv >= 25`, `llr_all >= 10.0`, `llr_tv >= 3.5`, tract-level alt/ref excess `>= 0.15`), leaving low-overlap pairs without sufficient transversion HMM power as unresolved in Tier 2.
5. **Negative-control suite:** Expanded Gate 3 from `200` to `600` negative controls (`200` distant cross-country `>= 10k` overlap, `200` distant cross-country `3k–12k` overlap, and `200` same-country cross-site pairs).
