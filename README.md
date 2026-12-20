# Ancient DNA Cross-Site Kinship & Haplotype Discovery (`adna-cross-site-kinship`)

A standalone public paleogenomic research repository evaluating scalable, ascertainment-invariant cross-site kinship and identity-by-descent (IBD) screening across published ancient DNA cohorts.

Routine paleogenomic pipelines run kinship detection within single excavations and apply imputation-based IBD (`ancIBD`) floors near 600,000 targeted SNPs for capture libraries and roughly 0.25× (~250,000 SNPs) for shotgun libraries, leaving cross-study genealogies and lower-coverage genomes under-screened. This repository pairs:

1. **Stage 1–2 (`AADR v66.p1` `2M` genotype screen, zero sequencing downloads):** Double-centered heterozygosity-normalized pairwise mismatch ($R_{\mathrm{dc}}$) and calibrated $Z$-scores ($Z_{\mathrm{all}}$, $Z_{\mathrm{tv}}$) across cross-site pairs, followed by a $0.75\,e_0$ two-state pseudo-haploid IBD1 hidden Markov model (all SNPs and transversions only) with derived-versus-reference allele-sharing symmetry checks.
2. **Stage 3 (Targeted raw-BAM validation):** Full diploid `GLIMPSE2` imputation, phased `ancIBD v0.8`, `1000G EUR`-AF calibrated unphased GP-Cotterman IBD1/IBD2 calling, imputation-free two-BAM raw pileup checks, Mendelian trio phasing and family nesting, low-heterozygosity ROH window screens, male chromosome X read-mixture audits, and diploid Mendelian gene-dropping pedigree simulations on candidate pairs.

## Studies

- [`01_viking_age_pilot/`](01_viking_age_pilot/README.md) — **Pilot 1: Viking-Age North Sea, Baltic & North Atlantic Horizon (`600–1250 CE`)**. Cross-site and cross-study kinship screen across `1,090` primary ancient genomes (`535,547` tested cross-site pairs; `13` publications; `16` countries; `624` sub-`600k`-SNP genomes, of which `430` fall below typical capture/shotgun imputation floors). Manuscript: [`01_viking_age_pilot/paper/paper.pdf`](01_viking_age_pilot/paper/paper.pdf).

- [`02_pacific/`](02_pacific/README.md) — **Pacific and Island Southeast Asia, 1–650 CE and 1242–1881 CE**. Independent screens of 79 early and 223 later people. Site review placed all three stronger later pairs below the 10 km threshold. Three weaker pairs remain unconfirmed. A [pooled calibration check](02_pacific/POOLED.md) flagged all 3,375 later Guam–Saipan comparisons. The [adaptive Pacific analyses](02_pacific/adaptive/README.md) include the period comparisons and read investigations.

- [`03_adaptive_kinship/`](03_adaptive_kinship/README.md) — **Learning nested population structure from ancient genotypes.** An optional [screen for new panels](03_adaptive_kinship/METHOD.md) learns a hierarchy on separate chromosome sets and estimates the expected sharing for each pair. It retained five [recurring Pacific groups](02_pacific/adaptive/figures/pacific.svg) and flagged none of the 3,375 later Guam–Saipan pairs. It recovered 93 of 128 testable Pacific controls and missed some independently supported Viking kin. The original screens remain available for comparison.

The [automatic marker stability workflow](03_adaptive_kinship/METHOD.md#automatic-marker-stability) fits a public panel and tests whether the same stretch recurs under 20 marker selections. The [benchmark and control results](03_adaptive_kinship/STABILITY.md) show how to interpret this measure alongside genome-wide evidence.

The [segment background experiment](03_adaptive_kinship/BACKGROUND.md) measures how often similar sharing occurs among other families. The wider search found stable segments in 20 of 35 pairs of known Pacific relatives missed by the combined regional screen. Four of the 20 had enough comparable pairs to resolve a top 5% rank.

Three Pacific pairs received detailed read checks. The [Epi Island pair](02_pacific/adaptive/EPI_READS.md) had conflicting genotypes throughout their selected stretches. For the [Anaguan pair from Saipan](02_pacific/adaptive/SAIPAN.md), the reads support several stretches of shared inheritance. A [genome-wide comparison of 31 inheritance models](02_pacific/adaptive/PEDIGREE.md) places the sharing in the first-cousin range while leaving several family histories possible. Their burials were at the same site and neither has a direct date.

A [Guam–Saipan comparison](02_pacific/adaptive/MARIANAS.md) that missed the adaptive screen ranked first for total sharing in a separate scan of all 3,375 inter-island pairs. The exploratory read analysis supports a possible family connection across 212 km. One sample fell short of the original coverage requirement for checking identity.

The [Mariana Islands family network](02_pacific/network/README.md) uses all 7,140 pairwise measurements among 120 people from Guam and Saipan. The search through recorded relatives identified three within-island comparisons with a three-way overlap across disjoint marker sets. Neither earlier adaptive screen advanced those pairs to segment checks. Their precise relationships remain open. The [offline explorer](02_pacific/network/outputs/explorer.html) shows the evidence for each comparison.

- [`04_eastern_mediterranean/`](04_eastern_mediterranean/README.md) — **Eastern Mediterranean.** The inventory covers earlier comparisons among 351 people from the Balkans, Anatolia and the Levant and identifies gaps in segment testing.

- [`05_americas/`](05_americas/README.md) — **The Americas before and around European contact.** The [continental sweep](05_americas/continent/README.md) tested 707,651 pairs among 1,223 people and recovered 139 of 196 recorded pairs. The regional fits brought the combined total to 153. The [pair explorer](05_americas/continent/outputs/explorer.html) compares the expanded analysis with regional fits, two Caribbean date groups and the [first six-area sweep](05_americas/sweep/README.md).

- [`06_kinship_benchmark/`](06_kinship_benchmark/README.md) — **What accounts for kinship discoveries?** A [cost calibration](06_kinship_benchmark/CALIBRATION.md) timed the adaptive scanner and READv2 on 128 and 256 people. In a [second calibration](06_kinship_benchmark/PLINK.md) on the larger panel, 20 of the adaptive ranking's top 25 pairs and 12 of PLINK's top 25 passed the same segment check. The Americas labels stayed sealed. In a separate [Swedish and Austrian recovery exercise](06_kinship_benchmark/recovery/README.md), both rankings filled the pooled top 25 with archive-listed relatives in each population. In Vienna the shared segment check then lost seven of PLINK’s 25 first-degree pairs, all with sparse marker overlap. The planned study compares [efficiency and recovery](06_kinship_benchmark/EFFICIENCY.md) as cohorts grow and [tests whether agents reproduce the procedure](06_kinship_benchmark/AGENT_TEST.md) across environments. The full comparison remains on hold.

## Data Policy & Reproducibility

All analyses use public ancient DNA archives (`AADR v66.p1`, ENA accessions, `1000 Genomes Phase 3`, UCSC `hg19ToHg38`) recorded with SHA-256 digests in each study's `outputs/inputs.tsv` and ENA provenance manifests. Large genotype matrices and raw sequencing intermediates remain outside Git inside `work/`; every study ships a standalone `verify.py` regression suite.
