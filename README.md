# Ancient DNA Cross-Site Kinship & Haplotype Discovery (`adna-cross-site-kinship`)

A standalone public paleogenomic research repository for cross-study kinship detection, multi-person pedigree reconstruction, curation auditing, and ancient-to-modern haplotype continuity across published ancient DNA archives (`AADR v66.p1`, Poseidon community archives, and public ENA/SRA alignments).

Routine paleogenomic pipelines analyze kinship within single excavations and restrict phased IBD calling (`ancIBD`) to genomes above roughly `1.0×` capture (`~600k` SNPs) or `0.25×` shotgun coverage, leaving cross-study genealogies, sparse or `UDG = minus` libraries, and non-West-Eurasian regions under-screened. This repository pairs imputation-free, structure-adjusted screening with targeted raw-BAM diploid validation and graph-level pedigree reconciliation.

## Current Baseline

The `genetic-networks` registry combines 45 primary panels and 13 evidence layers under `canonical-registry-v1` and `pair-support-v1` (release `5b5f6c49`). The [family review](67_unannotated_pedigrees/README.md#family-review-across-studies-66-and-67) extends the pedigree in release `fefae2d7`, the baseline used by Study 70, and [Study 71](71_west_eurasian_ancient_roots/README.md) closes West Eurasian Upper Paleolithic, Mesolithic, and Early Neolithic coverage.

- **Historical network scale.** The 14,475 historical individuals include 13,051 from AADR v66.p1 and 1,424 from Poseidon, Cell and ENA releases across 124 countries and 3,218 sites. The 7,706 measured chromosome segments link 3,885 pairs, including 202 across sites.
- **Family evidence.** The 7,502 pedigree records include 878 parent–child pairs (670 directed and 208 undirected), 506 full-sibling relationships from the joint review and 39 identity holds. Warnings on conflicting mitochondrial calls leave 14,549 Y and mitochondrial tree placements across 7,031 reference nodes.
- **What siblings inherited.** The [network inventory](13_parental_transmission/network_inventory/README.md) identifies 37 families with both parents and at least two children. At [Västerhus](13_parental_transmission/vasterhus_chr14/README.md) the father's genotype distinguished two maternal transmissions in a known match. In the [Asparn-Schletz comparison](63_karasuk3_consensus_snowball/asparn_schletz/README.md), the Austrian woman led 25 of 45 peers at newly resolved positions, short of the 36 required to support the full match.
- **Ancient-to-modern mesoscale continuity.** Calibrated diploid ROH benchmarks and haplotype probing across `3,121` deduplicated unrelated modern `.DG` genomes (`105` strata) in the Levant–Arabian transect ([Study 52](52_levant_palestinian_mesoscale/README.md)) and four non-European corridors spanning Africa/Indian Ocean, South/Central Asia, East/SE Asia, and the Americas/Oceania ([Study 70](70_non_european_mesoscale/README.md)).

## Companion Ecosystem & Navigation

| Resource | Role |
|---|---|
| [`STUDIES.md`](STUDIES.md) | Study results and stopping decisions (`01`–`67`, `70`–`80`) and proposed investigations |
| [`paper2/README.md`](paper2/README.md) | Cross-study manuscript scoping, empirical baseline, and late-2026 literature audit |
| [`paper2/HISTORICAL_FINDS.md`](paper2/HISTORICAL_FINDS.md) | Thematic historical and anthropological synthesis across Studies `1–67` and `70–71` |
| [`genetic-network-discovery`](https://github.com/dgoldman0/genetic-network-discovery) | Reusable Python/C/ROCm packages (`adaptive-kinship`, `genetic-kinship`, `genetic-network-discovery`) and cohort-packing / OOF-SVD / Stage-2 tools |
| [`genetic-networks`](https://github.com/dgoldman0/genetic-networks) | Versioned portable panels, evidence layers, lineage trees and the release bindings for the shared genotype bundle |

[Study 71](71_west_eurasian_ancient_roots/README.md) assembled the first
45-panel genotype bundle. Genetic Networks now maintains the
[verified shared copy](https://github.com/dgoldman0/genetic-networks/blob/main/GENOTYPES.md).
For a new cross-panel analysis, select the bundle by registry collection
and record the collection and merge manifest digests. Each study retains
its source genotypes, local subsets and original input pins for replay.

## Pipeline Architecture

Every regional panel, cross-panel sweep, and mesoscale study follows a pre-registered (`DESIGN.md`), multi-stage workflow:

1. **Ingestion, Polarity & Identity Hygiene:** Harmonizes `AADR v66.p1` (`2M` autosomal grid) with `GRCh37` `1240K` Poseidon releases (`trident` / `pack_panel.py`), enforces bidirectional `22`-autosome duplicate-skeleton guards (`p0 / baseline <= 0.65`) within and across studies, audits cross-consortium modern `.DG` technical replicates (`SGDP = HGDP/1000G`), checks `UDG = minus` damage symmetry, and reconciles `birth` dates, GPS offsets, and uniparental anomalies.
2. **Stage 1–2 — Imputation-Free Autosomal Screening & Pedigree Orientation:**
   - *Regional & global prescreening:* Hierarchical background-adjusted screening (`Adaptive Kinship 0.4.0`) and kin-free reference-basis out-of-fold SVD (`prescreen_global.py --basis-col cohort_role=isolated`) to prevent pedigree leakage in large cemeteries.
   - *Segment replication & local-peer calibration:* `20`-seed marker stability, transversion-gated `4`-way pHMM consensus, `6`-class substitution balance, `22`-chromosome leave-one-chromosome-out (LOCO) jackknifes, and ancestry-matched `30`-peer empirical null calibration (`stage2_validate.py`).
   - *Pedigree & ROH resolution:* Joint `3`-to-`6`-person pseudo-haploid likelihood models (`Genetic Kinship`), `Adaptive Kinship 0.4.0 first-degree --roh` masking with official `hapROH` calls to separate parent–child pairs from full siblings in endogamous families, and ROH-anchored naturally-phased probing of `>= 8 cM` ancient ROH blocks directly against modern diploid genomes.
3. **Stage 3 — Targeted Raw-BAM Diploid Validation:** On pivotal cross-site or ancient-to-modern leads with public ENA/SRA alignments, runs `GLIMPSE2_phase_avx512` diploid imputation (`1000G Phase 3` `1240K` reference), phased `ancIBD`, unphased `GP`-Cotterman IBD1/IBD2 calling, imputation-free raw-BAM `IBS0` pileup verification, male `chrX` read-mixture checks, and `Yleaf`/`HaploGrep3` uniparental audits.

## Interpreting Kinship and Pattern Analyses

Empirical calibration across Studies `01`–`75` documents six recurring constraints that govern how results in this repository are reported:

- **Transversion gating vs. sparse sensitivity:** Transversion-only scans suppress `UDG = minus` damage artifacts (and catch `70%` false-positive `_d.SG` clusters in uncalibrated all-SNP scans), yet can miss genuine low-overlap close kin on single chromosomes ([Study 8](08_joint_pedigrees/moedling/README.md), [Study 54](54_slavic_period/README.md)). Studies pair all-SNP and transversion screens, separating reproducible `>= 12 cM` segment links from genome-wide leads.
- **Lineal descent vs. separate parental paths:** When two relatives of a central individual share no jointly observed markers informing phase across the hub, a line of descent through that person and two separate lines meeting in them carry identical pairwise likelihoods ([Study 8](08_joint_pedigrees/README.md), [Study 18](18_joint_families/README.md)). Multi-person models explicitly retain both topologies unless additional relatives, uniparentals, or dates break the symmetry.
- **Population structure and small-deme founder bottlenecks:** High background sharing in island, foraging, or founder-bottlenecked cohorts (Marianas, Americas, Mesolithic Caucasus, Bronze Age Siberia) produces long shared tracts among non-pedigree strangers ([Study 2](02_pacific/README.md), [Study 65](65_seima_turbino_kotias_klde_stage3/README.md), [Study 70](70_non_european_mesoscale/README.md)). Every candidate is benchmarked against ancestry-matched local peers and diploid ROH tiers before attributing sharing to recent family kinship.
- **Runs of homozygosity in first-degree and ancient-to-modern tests:** Unmasked parental ROH mimics sibling IBD2 in pseudo-haploid first-degree calls, requiring `hapROH --roh` masking to recover true parent–child pairs ([Study 66](66_historical_metadata_and_pedigrees/README.md), [Study 67](67_unannotated_pedigrees/README.md)). Within an ancient run of homozygosity the two copies are similar, making it easier to screen for matches to modern genomes. Testing whether the same modern copy matches throughout requires sites where the modern copies differ ([Study 70](70_non_european_mesoscale/README.md)).
- **Archive metadata and dietary reservoir effects:** Curated compendiums retain inverted parent–child order, study-specific mtDNA corruption (`16%–18%` full-sibling discordance in two major releases vs. `0.39%` elsewhere), GPS errors, and BCE/CE typos; separately, freshwater and marine reservoir offsets shift accurate radiocarbon dates by `100–400` years in aquatic-reliant communities ([Study 60](60_pontic_volga_steppe_ba/README.md), [Study 62](62_ostorf_tangermunde_whg_kinship/README.md), [Study 66](66_historical_metadata_and_pedigrees/README.md), [Study 67](67_unannotated_pedigrees/README.md)).
- **Operating boundaries of autosomal local patterns (`Genetic Pattern Atlas`):** Two-copy EM pattern scoring is coverage-invariant and recovers discrete regional lineage blocks (`452` held-out-replicated markers once structural and deep Out-of-Africa/pre-LGM blocks are filtered; [Study 73](73_regional_lineage_markers/README.md)), tracks exact pseudohaploid transmission, parental-copy labeling, and multi-chromosome biography dissolution under out-marriage ([Study 74](74_pedigree_pattern_transmission/README.md)), and stays calibrated under `50%` coverage shifts and single-site kin clusters. At the population level, however, local patterns do not replace uniparental diversity (`H_mt - H_Y`) or IBD (`ibd_mm - ibd_ff`) for cemetery-wide residence inference ([Study 75](75_sex_biased_local_mobility/README.md): kin-deduplicated patrilocal effect drops `75%` to `p = 0.615`; `164`-site correlations all `p > 0.12`), nor do they outperform same-marker SNPs or `10`-PC ancestry for directional inter-community migration detection ([Study 72](72_ancient_migration_links/README.md): `0%–3.5%` recovery within West Eurasia, `7.0%` vs. `43.0%` for `pca10` cross-continentally, with `97%` of cross-continental contrast explained by `10` LOCO PCs).

In the [community simulations](76_community_pattern_persistence/README.md), more children could carry all four parts of a genetic pattern even as the association among those parts weakened. Across isolated sites, differences in the local frequencies of the parts accounted for nearly all the excess joint carriage in the wider founder comparison. In sparse samples, genome-wide ancestry detected the opening of those communities earlier and more often.

The [studies of ancestry and changing patterns](PATTERN_ANCESTRY.md) found that different families can account for two successive contacts. In simulations, overlapping patterns peaked in the expected order in 62 of 512 continuous histories and 74 of 512 histories in which the first population contributed no DNA to the last. Grouping the markers gave no demonstrated gain for ancestry prediction or family identification. No historical route qualified for scoring.

## Thematic Map of Studies

See [`STUDIES.md`](STUDIES.md) for the chronological catalog and study queue.

| Theme | Key Studies | Scope |
|---|---|---|
| **Regional Portable Panels** | [`01`](01_viking_age_pilot/README.md), [`02`](02_pacific/README.md), [`04`](04_eastern_mediterranean/README.md), [`05`](05_americas/README.md), [`14`](14_south_caucasus/README.md), [`15`](15_eurasian_steppe/README.md), [`17`](17_east_africa/swahili_coast/README.md), [`20`](20_middle_east/README.md), [`28`](28_silk_road/README.md), [`32`](32_roman_iberia/README.md), [`34`](34_roman_italy/README.md), [`36`](36_punic_greek_med/README.md), [`37`](37_carpathian_migration/README.md), [`41–42`](42_iron_age_nw_europe/README.md), [`44–45`](45_medieval_nw_europe/README.md), [`47–48`](48_steppe_altai/README.md), [`50–51`](51_poseidon_steppe_danube/README.md), [`54`](54_slavic_period/README.md), [`56`](56_viking_scandinavia/README.md), [`58–60`](60_pontic_volga_steppe_ba/README.md), [`64`](64_global_coverage_expansion/README.md), [`66`](66_historical_metadata_and_pedigrees/README.md), [`71`](71_west_eurasian_ancient_roots/README.md) | `45` disjoint `GRCh37` panels spanning Paleolithic through Early Modern Europe, the Mediterranean, Anatolia/Levant, Eurasia Steppe, Silk Road, Africa, South/East/SE Asia, Oceania, and the Americas |
| **Global Cross-Panel Sweeps** | [`09`](09_network_bridges/README.md), [`22`](22_network_sweep/README.md), [`27`](27_registry_update/README.md), [`46`](46_network_sweep/README.md), [`49`](49_network_sweep_22panel/README.md), [`53`](53_network_sweep_27panel/README.md), [`55`](55_pan_mediterranean/README.md), [`57`](57_isolated_connected_sweeps/README.md), [`61`](61_network_sweep_32panel/README.md), [`64/10`](64_global_coverage_expansion/10_unified_deep_sweep/README.md), [`71`](71_west_eurasian_ancient_roots/README.md) | Progressive `5`-panel to `45`-panel topology-partitioned OOF-SVD sweeps, cross-panel duplicate holds, and local-peer Stage-2 evidence layers |
| **Ancient migration** | [`72`](72_ancient_migration_links/README.md) | Pre-unblinding Stage 1 coverage-collapse audit (`1,400 -> 317` assessable, `100%` in `5–9` band) and `200`-draw calibration across `7` methods and `13` controls, halting before unblinding under the pre-registered stopping rule |
| **Autosomal Patterns & Regional Lineages** | [`73`](73_regional_lineage_markers/README.md), [`74`](74_pedigree_pattern_transmission/README.md), [`75`](75_sex_biased_local_mobility/README.md) | Exact two-copy EM audit separating `452` held-out-replicated regional autosomal lineage markers (`123` Tier-1 "mini-Y" candidates) from `2,103` Out-of-Africa/pre-LGM and `125` structural blocks (`Study 73`), held-out pedigree transmission, pseudohaploid calibration, multi-chromosome biography dissolution, and cross-scale `ibd_clade` integrity across `621` directed parent–child pairs (`Study 74`), and an atlas-wide `164`-cemetery benchmark of sex-biased local-combination exogamy against uniparental and IBD residence controls (`Study 75`) |
| **Marriage networks and pattern persistence** | [`76`](76_community_pattern_persistence/README.md) | Forward simulations of family transmission under six marriage rules and five changes over 20 generations. The [interactive figure](76_community_pattern_persistence/figures/communities.html) compares each pattern with its matched control. |
| **Ancestry and changing patterns** | [`77`](77_nested_pattern_ancestry/README.md), [`78`](78_ancestry_through_turnover/README.md), [`79`](79_pedigree_path_validation/README.md), [`80`](80_ancient_population_paths/README.md) | [Regional ancestry prediction, population continuity, family transmission and historical sampling](PATTERN_ANCESTRY.md) |
| **Targeted Diploid Stage-3 Validation** | [`37`](37_carpathian_migration/README.md), [`42`](42_iron_age_nw_europe/README.md), [`51`](51_poseidon_steppe_danube/README.md), [`62`](62_ostorf_tangermunde_whg_kinship/README.md), [`63`](63_karasuk3_consensus_snowball/README.md), [`65`](65_seima_turbino_kotias_klde_stage3/README.md) | Raw-BAM `GLIMPSE2`/`ancIBD` validation (Cífer-Pác–Mödling, Skåne–Bornholm, Ostorf–Tangermünde WHG, Seima-Turbino & Kotias Klde founder audits) and true-diploid Karasuk-3 consensus snowballing |
| **Directed Pedigrees & Curation Audits** | [`43`](43_late_antique_frontier_mtdna/README.md), [`66`](66_historical_metadata_and_pedigrees/README.md), [`67`](67_unannotated_pedigrees/README.md) | Atlas-wide `birth` unification, `670` directed `parent_child` arms, `hapROH --roh` orientation, `mtDNA`/`Y`/date forensics, and named historical burials (Winstrup, Béla of Macsó) |
| **Ancient-to-Modern Mesoscale Continuity** | [`12`](12_modern_network/README.md), [`19`](19_backward_snowball/README.md), [`52`](52_levant_palestinian_mesoscale/README.md), [`70`](70_non_european_mesoscale/README.md) | Phased Levant–Palestinian–Bedouin IBD/ROH transect (`Study 52`) and four-corridor non-European continuity, global diploid ROH calibration, and ROH-anchored probing (`Study 70`) |
| **Methods, Calibration & Benchmarks** | [`03`](03_adaptive_kinship/README.md), [`06–08`](08_joint_pedigrees/README.md), [`10–11`](11_collective_matching/README.md), [`13`](13_parental_transmission/README.md), [`18`](18_joint_families/README.md), [`21`](21_lineage_branches/README.md), [`29–31`](31_inverted_search/README.md), [`33`](33_breakpoint_review/README.md), [`35`](35_ibd2/README.md), [`38–40`](40_boundary_phase/README.md) | Adaptive structure adjustment, marker stability, `3`-to-`6`-person pedigree identifiability, IBD2 modeling, and factored phase-vs-boundary HMMs |

## Repository Structure & Verification

Each study directory (`NN_<slug>/`) is self-contained:

- `DESIGN.md` — pre-registered cohort rules, controls, and statistical thresholds.
- `README.md` — takeaway-first results summary and caveats.
- `outputs/` — tracked TSVs, `inputs.tsv` SHA-256 provenance manifests, and exported `panel.jsonl` / `evidence_layer.jsonl` artifacts.
- `figures/` — publication-ready summary PNG/PDF figures.
- `verify.py` — standalone offline regression suite checking counts, provenance digests, invariants, and absence of hardcoded private paths (run `python3 <study>/verify.py`).

Large genotype archives, BAMs, and working caches remain outside Git in `work/` directories.

## Data Policy & License

All analyses use public ancient and modern genomic archives (`AADR v66.p1`, Poseidon `community-archive`, ENA/SRA accessions, `1000 Genomes Phase 3`, UCSC `hg19ToHg38`) recorded with SHA-256 digests in each study's `outputs/inputs.tsv` and download manifests. No personal or private genomic data are stored or referenced in this repository.

Code in this repository is licensed under the [MIT License](LICENSE). Derived tables, portable panels, figures, manuscripts, and documentation are licensed under [CC BY 4.0](LICENSE-DATA). Upstream public genomic archives remain governed by their original terms and citation requirements.
