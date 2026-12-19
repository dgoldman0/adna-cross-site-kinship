# Independent Review of the Viking-Age Pilot Manuscript

**Reviewed state:** commit `011cddc` (2026-12-19). Line numbers refer to `paper/paper.tex` and to the scripts at that commit. Review date: 2026-12-19.

**Method of review.** The manuscript, `DESIGN.md`, both README files, the Stage 2 script, the post-processing script, the figure script and the relevant parts of the three Stage 3 scripts were read against the tracked result tables. Every number in the manuscript was traced to a tracked file or recomputed. The Stage 2 screen was re-run in a scratch copy. The three principal results were then re-derived with separately written code on three data layers: the public AADR pseudo-haploid genotypes, the saved imputed genotype files, and freshly fetched X-chromosome read slices for the five Polish males. Source papers, ENA records and DOIs were checked directly. Section 4 specifies each reviewer analysis so it can be implemented in tracked scripts with tracked output tables; the reviewer's own scripts and logs sit outside version control in the gitignored `work/review_2026-12-19/` of the working copy used for the review.

## 1. Outcome

The three results the manuscript rests on are present in the data and reproduce with independent code. One substantive error affects the headline: the relationship degree is stated one step too close. The Stage 2 Methods describe an earlier engine than the tracked script, the count of threshold-qualifying pairs is understated, and several interpretive labels and source descriptions need correction.

| Claim | Status | Basis |
|---|---|---|
| VK20 shares recombination-bounded IBD1 with wes056, her mother mbv111 and her brother mbv250; the chromosome 1q segment runs through the father mbv190 | Reproduced | Sections 2.1, 4.1, 4.2 |
| The pair is previously unreported | Supported as far as tested | Section 5 |
| VK20 and mbv111 are third-to-fourth degree relatives | **Incorrect: fourth-to-fifth degree** | Section 3.1 |
| PCA0244 and PCA0246 are full brothers, unannotated in the source publication | Reproduced | Section 2.2 |
| PCA0333 × PCA0386 is a contamination artifact | Reproduced with stronger evidence than the manuscript cites | Sections 2.3, 3.4 |
| 13 pairs clear the Bonferroni threshold of 4.43 | **Incorrect: 43 pairs meet the stated thresholds; the Bonferroni value is 5.21** | Section 3.3 |
| Stage 2 Methods (SNP count, baseline, variance, thinning) | **Do not match the tracked script** | Section 3.2 |

## 2. Results that hold

### 2.1 VK20 and the Västerhus family

**AADR genotypes.** Inside the 13 autosomal ancIBD segments of at least 8 cM, the VK20 × wes056 pseudo-haploid mismatch rate is 0.756 ± 0.014 of the rate outside them (16,752 SNPs inside, 233,233 outside) and 0.758 ± 0.030 on transversions; one shared haplotype predicts 0.750. The same segment set applied to VK20 against 864 other cohort members gives ratios with mean 0.993, SD 0.023 and minimum 0.910; applied to wes056 against 991 others it gives mean 1.009, SD 0.021 and minimum 0.938. The pair lies 10.2 and 12.2 SD below those distributions. A segment-agnostic scan of 670 windows of 15 cM places 18 of the 20 most depressed windows inside reported segments, against 13% of all windows. These genotypes derive from the same sequencing reads through a separate genotype-calling pipeline.

**Saved imputed genotypes** (sites with genotype posterior at least 0.99 in both individuals, panel allele frequency 0.05–0.95):

| Pair | Region | Opposite-allele rate |
|---|---|---|
| VK20 × wes056 | inside 13 segments / outside | 4 / 31,911 = 0.01% vs 39,844 / 363,738 = 10.95% |
| VK20 × mbv111 | inside 17 segments / outside | 10 / 37,503 = 0.03% vs 34,930 / 336,017 = 10.40% |
| wes056 × mbv111 | all autosomes | 37 / 422,467 = 0.009% (parent–offspring) |
| VK20 × mbv250, chromosome X | inside 71.5–123.5 Mb / outside | 29 / 15,014 = 0.19% vs 6,043 / 26,637 = 22.7% |
| VK20 × mbv190, chromosome X | inside / outside | 3,533 / 14,991 = 23.6% vs 6,188 / 26,636 = 23.2% |
| VK20 × mbv111, chromosome X | inside / outside | 1 / 10,958 vs 2,481 / 17,898 = 13.9% |

Along the X chromosome in 10 Mb bins the VK20 × mbv250 haploid mismatch is 0.21–0.30 from 0 to 50 Mb, 0.001–0.016 from 50 to 120 Mb and 0.18–0.30 beyond 120 Mb.

**Parental origin by trio phasing.** At sites where mbv111 is homozygous, wes056 is heterozygous and VK20 is homozygous, VK20 carries either the daughter's paternal allele or her maternal allele. The chromosome 1q segment shows 196 paternal-allele sites and 4 maternal-allele sites. The other twelve segments of at least 8 cM are maternal, eleven of them with 0–9 contrary sites against 84–1,604 concordant ones; the 8.44 cM chromosome 16 segment shows 15 contrary sites of 87. The genome-wide background outside all segments has 17,025 paternal-allele and 43,107 maternal-allele sites.

**Family structure.** Krzewińska et al. (2026) list mbv111, mbv190, mbv250, mbv251 and wes056 as kindred-1, identify wes056 and mbv250 as full siblings and mbv250 and mbv251 as father and son, and report HLA haplotypes shared in the pattern expected with mbv190 and mbv111 as parents. This project's own tracts show parent–offspring sharing between wes056 and each of mbv111 and mbv190, and 6.66 cM between mbv111 and mbv190 on the anchor chromosomes, which fixes wes056 as their child. The same article reports that wes056 was buried with one of two scallop shells recovered at Västerhus. "Lady 56" is the name used in Stockholm University's news release for that article.

**Provenance.** All ten ENA run accessions exist with the sample aliases and MD5 checksums recorded in the three provenance tables. The installed segment caller reports version 0.8.

### 2.2 Rumin brothers and a third relative

The AADR recomputation gives a double-normalised mismatch of 0.752 ± 0.013 for PCA0244 × PCA0246 on 17,228 shared SNPs, the first-degree value. Chromosome-level values spread from 0.52 to 0.95 (heterogeneity chi-square 35.7 on 21 degrees of freedom with conservative standard errors), against 5.4–18.5 for the three unrelated Polish control pairs and 8.2 for PCA0333 × PCA0386. At full overlap, annotated parent–offspring pairs in the cohort show chromosome SDs of 0.016–0.024 and annotated sibling pairs 0.076–0.110. X-chromosome reads place the two males at 0.090 ± 0.025 of the expected mismatch (1,134 sites), against a mean of 0.79 for eight unrelated male pairs, with one unshared stretch at 80–120 Mb; that block pattern belongs to brothers.

Stolarek et al. (2023) flag relatives through sample names in their Table S1. Seventeen samples carry a flag, all within single sites (Kowalewko, Markowice, Poznań-Śródka, Santok), and neither Rumin sample is among them. Their supplementary text states that READ was run separately for each location with default parameters and that only first-degree relatives were considered.

**New observation.** PCA0247, the third Rumin genome above the source publication's 10,000-SNP threshold, appears related to both brothers: 0.853 ± 0.034 with PCA0244 (2,994 SNPs) and 0.787 ± 0.033 with PCA0246 (2,740 SNPs). PCA0245 is unrelated to all three (0.96–1.01). This observation is what makes the masking argument at line 189 work: with one unrelated genome among three, the site median equals the unrelated value and READ returns 0.75 for the brothers; with all three pairs depressed, the median itself is a relative-pair value and the brothers normalise to about 0.95.

### 2.3 PCA0333 × PCA0386 is a library mixture

Both individuals are male with the same Y haplogroup call and different mitochondrial haplogroups, and the autosomal depression (0.799 ± 0.027 in AADR, 0.783 ± 0.028 in the raw-read test) is uniform, so a father–son pair fits the autosomal evidence as well as contamination does. The X chromosome separates the two: a father and son share no X, maternal relatives share it in blocks, and a mixture at fraction c lowers haploid mismatch uniformly to 1 − c of the unrelated level.

| Pair (X-chromosome reads) | All SNPs | Transversions |
|---|---|---|
| PCA0333 × PCA0386 | 0.462 ± 0.040 (n = 1,546) | 0.492 ± 0.056 (n = 508) |
| PCA0244 × PCA0246 | 0.090 ± 0.025 (n = 1,134) | 0.055 ± 0.025 (n = 357) |
| Eight unrelated male pairs | 0.70–0.88, mean 0.79 | 0.71–0.88 |

The PCA0333 × PCA0386 value is even along the chromosome (0.44, 0.51, 0.25, 0.55, 0.45, 0.45, 0.52, 0.51 in 20 Mb bins). It implies a shared-read fraction of about 0.42, and the autosomal value of 0.80 implies 0.40 through 1 − c/2. Split by sequencing run, PCA0386's reads compare with PCA0333 as follows, with PCA0244 as an unrelated reference:

| PCA0386 run group (read-name prefix) | vs PCA0333 | vs PCA0244 |
|---|---|---|
| `M_ST-E00181:681:HWLGHCCXY:8` | 0.493 ± 0.042 (n = 1,393) | 0.772 ± 0.084 |
| `MT_ST-E00181:681:HWLGHCCXY:8` | 0.196 ± 0.075 (n = 175) | 1.04 ± 0.28 |
| `SND00105:1154:CBYGWANXX:3` | 0.148 ± 0.060 (n = 185) | 0.86 ± 0.16 |

PCA0333's own reads come from `K00156:183:HMHNLBBXX:3` and `HWUSI-EAS1865:43:FC:8`, so no flowcell is shared and the mixture arose at the extract, library or labelling stage. Within-library X-chromosome read discordance is 0.086 ± 0.016 in PCA0386 against 0.012–0.027 in the other four libraries. The deposited BAMs contain chromosomes 1–22, X and Y only, so a mitochondrial mixture test is unavailable from them.

### 2.4 Stage 2 reproducibility and calibration

A re-run of the tracked Stage 2 script reproduces the gate table, the 13 tiered pairs and their tracts. Values agree to within 0.02 in Z and 0.01 elsewhere; the top-400 candidate export reorders 32 rows because near-ties change with floating-point summation order. The run retains 756,691 SNPs (158,179 transversions), reports a distant-pair Z SD of 1.013 across 399,364 baseline pairs, and peaks at 4.7 GB of memory. The left tail of the Z distribution holds 3 pairs at or below −4.43 against 2.5 expected under a standard normal, so the scale is sound; the right tail holds 52.

## 3. Corrections

### 3.1 Relationship degree (required)

`stage3_postprocess_and_redteam_verification.py`, lines 701–702, sets each ancestor's sharing probability to 2^−m for a path of m meioses. The correct per-ancestor IBD1 probability is 2^−(m−1): two half-siblings (m = 2) share one parental haplotype at half of all loci. The comment block above the loop checks the formula against kinship coefficients in place of IBD1 probabilities. Every model in the "upgraded" table therefore carries the sharing of the next degree out.

Three lines of evidence agree:

1. The project's first simulation (`stage3_cluster1_bam_validation.py`, lines 959–1030) uses the correct probability and gives medians of 834, 402, 194, 90 and 41 cM for degrees 3–7 (`outputs/c1_pedigree_posterior.tsv`). The upgraded table gives 414, 197, 94, 42 and 17 cM for the same labels (`outputs/c1_upgraded_pedigree_posterior.tsv`).
2. An independent gene-dropping simulation (Section 4.3) reproduces theory and the first simulation:

| Degree | Relationships simulated | Expected IBD1 (cM) | Median, segments ≥ 8 cM | 5–95% |
|---|---|---|---|---|
| 3 | first cousins; great-avuncular; half-avuncular | 886 | 833–854 | 565–1,160 |
| 4 | first cousins once removed; half first cousins; great-great-avuncular; half great-avuncular | 443 | 400–412 | 218–647 |
| 5 | second cousins; first cousins twice removed; half first cousins once removed | 222 | 193–198 | 73–371 |
| 6 | second cousins once removed; half second cousins | 111 | 90–94 | 18–209 |
| 7 | third cousins; half second cousins once removed | 55 | 40–41 | 0–123 |

3. With the manuscript's own four summary statistics and kernel bandwidths, the corrected posterior is:

| Target | Degree 3 | Degree 4 | Degree 5 | Degree 6 | Degree 7 |
|---|---|---|---|---|---|
| VK20 × mbv111 (316.46 cM, 10 segments ≥ 12 cM, longest 64.27 cM) | 0.2% | 56.5% | 42.0% | 1.3% | 0.1% |
| VK20 × wes056, maternal segments (225.16 cM, 7 segments ≥ 12 cM, longest 64.30 cM) | 0.0% | 14.0% | 67.8% | 17.3% | 0.9% |

The manuscript's percentages (56.8 / 41.8 / 1.5 and 15.3 / 67.1 / 16.8 / 0.9) are correct and its labels are shifted by one. The supported statement is **fourth-to-fifth degree for VK20 × mbv111** (first cousins once removed or half first cousins, through second cousins) and **fifth-to-sixth degree for VK20 × wes056**.

Places to change: abstract (line 48), Figure 2C and its caption (146), Results (176), Discussion (222, twice, and "within two to four generations of her lifetime"), `README.md` line 52 of the pilot directory, and the figure script's degree axis. The fix in code is `p_lin = 2.0 ** (-(m - 1.0))`; re-running `run_upgraded_pedigree_posterior()` takes seconds.

Two related points. The "empirical Scandinavian unrelated background distribution" (line 92) is an assumed distribution, a Poisson(0.45) number of segments of 8 cM plus an exponential with mean 4.5 cM (lines 747–755); no data enter it. Neither simulation models segments missed at 0.57× and 0.8× coverage, so true sharing can exceed the observed totals. That consideration favours the fourth-degree end for mbv111. A third-degree relationship would require more than 40% of the shared length to go undetected, since the simulated fifth percentile for third degree is 565–595 cM.

### 3.2 Stage 2 Methods text versus the tracked script

| Manuscript (line) | Tracked script and re-run |
|---|---|
| Comparisons span 1,115,442 SNPs after masking (65) | 1,243,531 autosomal SNPs in the manifest; 1,229,976 after the two masks; 977,108 polymorphic; **756,691** after the filter the engine applies (at least 50 calls and heterozygosity ≥ 0.02), of which 158,179 are transversions. No filter combination gives 1,115,442 |
| Baseline is the median over pairs beyond 500 km, at least 25 pairs, scaled by a global distant median (71) | Median over all primary individuals at any distance with at least 3,000 shared SNPs, scaled by the median of those medians (lines 604–613) |
| Z combines a weighted 22-chromosome jackknife variance with binomial variance (75) | No jackknife. SE is the square root of 0.65 / expected mismatches plus a variance floor from the distant-pair MAD, then rescaled to unit MAD (lines 654–667) |
| One-sided Bonferroni threshold 4.43 for α = 0.05 / 535,547 (75) | That α corresponds to Z = 5.21. Z = 4.43 has a one-sided tail of 4.7 × 10^−6 and is the Bonferroni value for about 10,600 tests |
| HMM over 25,771 SNPs thinned at 0.1 cM, 13,700 transversions (77) | Pair-specific greedy thinning of jointly covered SNPs at 0.035 cM (lines 48–49, 386–398) |
| Tier 1 as a single conjunction (77) | Three alternative branches (lines 826–833). The single conjunction gives the same tier for all 13 tiered cross-site pairs and all 68 annotated pairs, so it can stand if described as equivalent on this cohort |
| Negative controls: distant high-coverage pairs; distant low-coverage pairs below 600,000 SNPs (77) | Defined by pair overlap: at least 10,000 shared SNPs, and 3,000–12,000 shared SNPs, both at 1,000 km or more across countries (lines 734–751). Both genomes exceed 600,000 SNPs in 50 of the 200 "high-coverage" pairs |
| End-masking with `bamUtil trimBam` (88) | A pysam routine that lowers the base quality of the first and last 5 bases to 2 |
| Mapping quality ≥ 30 and base quality ≥ 30 (88) | Several audits use mapping quality ≥ 25; pileups use base quality 20, 25 or 30; the damage-stratified test uses 25 and 20 with 3 bp read ends excluded |
| Runs of homozygosity measured with hapROH (90, 139) | Windows of 2 cM with imputed heterozygosity below 1.5%, merged when at least 8 cM (post-processing script, lines 583–606). hapROH is imported nowhere in the scripts and is absent from the analysis environment that holds the segment caller |
| "Blind" recovery of 68 of 68 annotated relatives (98) | The 68 are annotated pairs with at least 3,000 shared SNPs and 600 transversions; 67 are within-site. All 68 meet the Z thresholds; 49 reach Tier 1 and 19 fall in Tier 2. Thresholds were tuned on this cohort |

Two statements in this section check out: the 0.75 emission factor for one shared haplotype under single-read sampling, and the distant-pair SD of 1.013.

### 3.3 Threshold and the number of qualifying pairs (line 107, Table 1, Figure 1)

| Quantity | Count |
|---|---|
| Cross-site pairs among 1,090 primary genomes | 575,594 |
| With at least 3,000 shared SNPs and 600 transversions (the tested set) | 535,547 |
| Z_all ≥ 4.43 | 52 |
| Z_all ≥ 4.43 and Z_tv ≥ 2.0 | **43** |
| of which both libraries are damage-restricted (`_d`), never scored | 9 |
| of which scored and removed by genome-wide allele-sharing sign checks | 21 (one also involves a damage-restricted library) |
| of which tiered (Table 1) | 13 |
| Z_all ≥ 5.21 and Z_tv ≥ 2.0 | 19; of the 13 tiered pairs, 8 (all five Tier 1 pairs and three Tier 2 pairs) |

The manuscript states the sign check as a flag and as a Tier 1 requirement inside segments; the exclusion of pairs that fail it genome-wide, and the exclusion of damage-restricted libraries, are unstated. Removed pairs include VK518 × SHK001 at Z = 9.81, above the VK20 × wes056 value of 8.66, and enb508 × wes056 at 5.60. None of the 21 scored pairs approaches Tier 1 (largest LLR_all 6.87), so the Tier 1 set stands. Figure 1A draws these pairs as grey points above the threshold line under the legend entry "Sub-Bonferroni cross-site triggers".

### 3.4 Tier 2 is unresolved; Cluster 2 and Cluster 3 reasoning

**Tier 2 and overlap.** Among the 68 annotated relatives, the 49 in Tier 1 have 27,543–500,046 shared SNPs and the 19 in Tier 2 have 3,466–42,158. All 16 annotated relatives with fewer than 20,000 shared SNPs fall in Tier 2. The three Polish pairs have 4,236, 7,911 and 7,078, so their failure in the transversion HMM carries no evidence against kinship, and "rejected", "filtered out all 8 non-kinship triggers" (lines 135, 218) and the Figure 1 caption overstate what Tier 2 shows. The "regional drift" and "local drift" outcomes in Table 1 rest on no test; with a threshold of 4.43, about 2.5 null pairs are expected beyond it by chance alone.

**Cluster 3 (line 214).** The conclusion is supported (Section 2.3); the three listed diagnostics are weak:

1. The Stage 2 HMM has 842 transversions for this pair and cannot form tracts at that density for any relationship.
2. A uniform profile across 22 chromosomes with no IBD0 chromosome is also the parent–offspring signature.
3. The damage test cites PCA0333's deaminated reads at 1.31 ± 0.22 (n = 37); the reciprocal stratum reads 0.77 ± 0.17 (n = 44), and the two combine to 0.97 ± 0.14. Damage stratification addresses modern contamination and is uninformative about mixing between two ancient libraries.

The X-chromosome read analysis is the evidence that decides the case and belongs in this paragraph with a tracked script and table. Published X-chromosome contamination of 3.83% for PCA0386 understates a mixture near 40%.

**Cluster 2 (line 212, Table 1, Table 3).** Raw transversion mismatch for PCA0238 against the two brothers is 0.934 ± 0.027 and 0.931 ± 0.029, with the third-degree expectation at 0.9375 and the PCA0238 × PCA0333 control at 0.987 ± 0.021. The data cannot separate third-degree kinship from no relationship at this coverage, and "unresolved" is the supported label; "reference bias" is an untested attribution. PCA0238, PCA0244 and PCA0246 share the sequencing lane `K00171:324:HGJGFBBXX:3`, so read bleed into the lowest-yield library is a candidate explanation that would depress mismatch with both brothers equally. X-chromosome reads sit at the unrelated level (0.77 ± 0.07 for both) and are uninformative for relationships without a shared X.

**Normalisation in Table 3.** The Polish background constant is the median of the three control pairs' raw values (Polish script, lines 472–480), which is the PCA0244 × PCA0333 value. That pair's 1.000 follows by construction.

### 3.5 Source descriptions and numeric slips

| Line | Current text | Supported statement |
|---|---|---|
| 189 | Pair "retained in their unrelated cohort (Table S6)" | Table S6 holds per-individual f4 results for 542 individuals and includes all 17 flagged relatives. The supported citation is the absence of a flag in Table S1 |
| 189, 220 | Site-median normalisation masked the relationship | Holds once PCA0247's relatedness to both brothers is reported (Section 2.2) |
| 220 | Double-centering exposes within-site and cross-site relatives simultaneously | The Stage 2 run scores cross-site pairs and annotated pairs only; the Rumin pair entered through Stage 3 follow-up. Its within-site value (0.752 ± 0.013) can be reported from the all-pairs matrix |
| 189 | IBD0 chromosomes 11, 15, 22; IBD2 chromosomes 3, 13, 14 | Chromosome 11 carries 83 cM of IBD2 calls and chromosome 3 is mixed (119 cM IBD1, 79 cM IBD2). Chromosomes 15 and 22 (dosage mismatch 0.88 and 0.94) and 13 and 14 (0.66 and 0.67) are the supported examples, as the Figure 3 badge states |
| 48, 189 | 2,176 cM IBD1 and 601 cM IBD2 | The split is soft at this coverage: chromosome 17, called 100% IBD1, and chromosome 14, called IBD2, show the same dosage mismatch (0.667 and 0.668). The sibling inference rests on the IBD0-rich chromosomes and the first-degree mean |
| 150 | mbv111 X segment 67.97–123.49 Mb | Starts at 50,712,482 bp (76.68 cM) in `k1_ancibd_tracts.tsv` |
| 150 | 52.38, 27.71 and 17.24 cM | 52.39, 27.70 and 17.17 cM in the tracked table |
| 150 | Every major maternal segment nests inside the parent tract | The chromosome 3 segment in wes056 extends 2.6 cM beyond the mother's distal end in ancIBD and nests in the second engine; "within boundary resolution" is accurate |
| 174 | 195 and 31 forced paternal transmissions | Chromosome 1q: 196 paternal-allele sites against 4. The 6.43 cM chromosome 3 call: 31 against 141, which gives no paternal assignment. No tracked script or table produces these counts |
| 212 | Polish baseline shifted by 0.35% | No tracked source |
| 88 | 99.90% of markers lifted | No tracked source (per-chromosome match rates are tracked) |
| 214 | Profile "near 0.81"; X depression 0.150; IBS0 0.010 | Column mean is 0.830. The imputed X mismatch recomputes to 0.133 (posterior ≥ 0.99) and 0.162 (≥ 0.90), against 0.169–0.177 and 0.196–0.211 for PCA0386's unrelated pairs; no tracked table holds these values |
| 48, 189, 212 | 0.13× / 0.11× and 0.064× "genome-wide" | These are chromosome 22 depths over its full length. AADR reports 0.21×, 0.18× and 0.09× on 1240k targets; the source publication reports 0.24×, 0.23× and 0.10× |
| 189 | PCA0244 dated 1000–1200 CE | Direct radiocarbon date 1024–1155 calCE (95.4%) in AADR and the source Table S1 |
| 57, 107 | Four published cross-site controls | AADR annotates VK183–VK187 (third degree) only; it lists VK342 as a second-degree relative of VK354 at the same site and VK517–VK527 as first-degree relatives. The source's main text reports "two pairs of kin" excavated hundreds of kilometres apart without sample IDs. Cite the supplementary note or table that names VK342 with VK517 and VK527 |
| 222 | VK20 "carrying predominantly Swedish-like ancestry" | The source's main text says eastward movements mainly involved "Swedish-like" ancestry; an individual value for VK20 needs its supplementary table |
| 107 and elsewhere | Skomsta | AADR's rendering of Skämsta |
| 250, 256 | Reference details | Akbari et al.: Nature 654, 419–428 (2026). Rodríguez-Varela et al.: Cell 186, 32–46.e19 |
| `outputs/c1_ena_provenance.tsv` | Approximate sizes | ENA lists 1,716,481,840 bytes for the VK20 file and 7,576,989,143 for the wes056 file, deposited as `wes056_mapped_dedup_filtered_rsc.bam`; the MD5 values match |

### 3.6 Framing

**Genomes below 600,000 SNPs.** Of the 624, 551 are shotgun genomes and 73 are capture genomes. The 600,000-SNP guideline applies to capture data; for shotgun data the segment caller's authors accept about 0.25× coverage, which corresponds to roughly 250,000 SNPs, and 194 of the 551 exceed that level. VK20 itself meets the imputation-quality threshold (line 139). The unscreened share is therefore smaller than 57.2%, and the VK20 result illustrates a cross-study gap more than a coverage gap.

**Pre-registration.** `DESIGN.md` specifies a state-1 emission of 0.5 × background, about 220,000 transversions, a single negative-control gate of 200 pairs and discovery thresholds in total cM and LLR_tv ≥ 15. The final engine differs on each, and the repository history begins after the analysis. The manuscript's disclosure at line 77 is accurate; the "pre-registered" label in the README files and `DESIGN.md` is the part to revise.

### 3.7 Figures, tables and the verification suite

- **Figure 1A:** points above the threshold line carry the "Sub-Bonferroni" legend entry; the legend still reads "0 false positives" and "blind".
- **Figure 2C:** degree axis labels shift by one (Section 3.1).
- **Table 1:** at 1.3 pt column separation the LLR_tv and Outcome columns touch, and the "Three Gotland pairs" row runs its ranges together.
- **`verify.py`:** all 72 checks pass at this commit. The suite tests file presence and loose thresholds and is silent on every item in this section. A check that the simulated third-degree median lies near one quarter of the map length would have caught the degree error.

## 4. Reviewer analyses

### 4.1 Segment test on AADR genotypes

Inputs: the packed cohort matrix, the roster and the SNP manifest used by Stage 2; the ancIBD rows of `outputs/c1_ibd_tracts.tsv`. SNPs: the two masks, at least 50 primary calls, heterozygosity ≥ 0.02. For a pair, R = mismatches / sum of 2p(1 − p) over jointly called SNPs, computed inside and outside the union of segments of at least 8 cM; the statistic is the ratio of the two, with SE from the mismatch counts. The null comes from the same statistic for the target individual against every other primary with at least 1,500 SNPs inside the segments. The window scan uses 15 cM windows stepped by 5 cM with at least 150 SNPs.

### 4.2 Imputed-genotype checks and trio phasing

Inputs: the per-chromosome HDF5 files written by the Stage 3 scripts. Sites: maximum genotype posterior ≥ 0.99 in every individual used, panel allele frequency 0.05–0.95. Autosomes: among sites homozygous in both individuals, the share with opposite alleles, inside versus outside segments. X chromosome: haploid allele mismatch for male pairs; for a female partner, opposite alleles at her homozygous sites; non-pseudo-autosomal positions only. Trio phasing: sites with mbv111 homozygous, wes056 heterozygous and VK20 homozygous; count VK20 matching the allele absent from the mother (paternal) or the mother's allele (maternal), per segment and outside all segments.

### 4.3 Gene-dropping pedigree simulation

Founders carry uniquely labelled haplotypes on 22 autosomes with the sex-averaged lengths of `AUT_CHR_MORGANS` (3,545 cM). Each meiosis draws a Poisson number of crossovers at uniform positions with a random starting haplotype. Full-collateral relationships descend from two full siblings, half-collateral from two half-siblings, with unrelated spouses in every later generation. IBD1 is the union of stretches where a haplotype of each individual carries the same founder label; statistics are the summed length of segments ≥ 8 cM and ≥ 12 cM, the number ≥ 12 cM and the longest. Sixteen relationships from degree 2 to 7 were run at 5,000 replicates; mean total sharing equals the theoretical value for each. Posteriors use the manuscript's Gaussian kernel with bandwidths 28, 22, 1.3 and 9 and equal prior weight per degree.

### 4.4 X-chromosome read test for male pairs

Reads: chromosome X slices of the five PRJEB48333 BAMs fetched through the deposited index files (7.1, 14.9, 14.3, 25.5 and 4.2 MB). Sites: 222,046 biallelic 1000 Genomes Phase 3 SNPs with panel allele frequency 0.05–0.95 between 2,699,521 and 154,931,043 bp, excluding 88.4–92.4 Mb; 74,582 are transversions. Read filters: mapping quality ≥ 30, base quality ≥ 30, no duplicates or secondary alignments, 5 bases at each read end excluded. For each library and site, count reference and alternate reads. Between two libraries, the statistic is the expected mismatch of one random read from each, summed over jointly covered sites and divided by the sum of 2p(1 − p); SE from a delete-one jackknife over 5 Mb blocks. Unrelated male pairs give about 0.79 under this normalisation. Within a library, the discordance of two distinct reads at sites with at least two reads, on the same denominator, estimates 2c(1 − c) of the unrelated level for a mixture of two males. Strata: reads grouped by the instrument, run, flowcell and lane fields of the read name, and by read length.

### 4.5 Within-site Rumin pairs

The statistic of Section 4.1 without segments: R for each pair, divided by the product of the two individuals' median R against all primaries and multiplied by the cohort median, with per-chromosome values and a heterogeneity chi-square. Standard errors use the square root of the mismatch count and are conservative by roughly a quarter.

## 5. External sources checked

| Source | What was checked | Result |
|---|---|---|
| Crossref | All 14 DOIs in the reference list | Each resolves to the cited title and journal; two reference details to complete (Section 3.5) |
| ENA portal | Ten run accessions, file names, sizes, MD5 | Aliases and MD5 values match the provenance tables |
| AADR v66.p1 annotation | Dates, sites, haplogroups, family annotations, assessments for the key samples | Consistent with the manuscript except the items in Section 3.5; the file digest matches `outputs/inputs.tsv` |
| Stolarek et al. (2023), main text, supplementary text and tables | Kinship procedure, Table S1 flags and contamination values, Table S6 contents, Rumin SNP counts | Per-site READ confirmed; contamination values as transcribed (PCA0333 mitochondrial 25%, PCA0386 X chromosome 3.83% ± 2.06%); Rumin genomes above 10,000 SNPs are PCA0244, PCA0246 and PCA0247 |
| Krzewińska et al. (2026), main text | Kindred-1 membership, relationships, scallop shell, accession, methods, any external relatives | As in Section 2.1; no mention of Staraya Ladoga, VK20 or relatives outside the study's sites |
| Stockholm University news release, 10 July 2026 | "Lady 56", shell, relatives | Name and shell confirmed; relatives listed as parents, brother and two daughters; no external relatives |
| Margaryan et al. (2020), accepted manuscript | Kinship statements, Ladoga ancestry | Main text only; see Section 6 |
| Web searches | Any prior report linking VK20 to Västerhus | None found |

The news release lists two daughters of wes056, and the article lists her nephew mbv251. Each offers a further Mendelian test of the VK20 segments.

## 6. Unverified items

- The supplementary note and tables of Margaryan et al. (2020): the sample IDs of the Öland–Skämsta relatives and VK20's individual ancestry proportions.
- The text of Rodríguez-Varela et al. (2023) on wes056.
- The raw-read numbers for VK20, wes056 and the kindred-1 samples at read level; their BAMs are deleted, and the checks in Section 2.1 use the saved imputed genotypes and AADR.
- The 99.90% liftover rate and the 0.35% Polish baseline offset.
- The supplementary pedigree figure of Krzewińska et al. (2026), where the parental labels for mbv111 and mbv190 are expected.
- Whether the repository URL in Data Availability resolves.

## 7. Suggested order of work

1. Correct the sharing probability, re-run the pedigree posterior, regenerate Figure 2C and update the degree wording at lines 48, 146, 176 and 222 and in the README.
2. Rewrite the Stage 2 Methods paragraphs from the tracked script (Section 3.2) and restate the threshold and pair counts (Section 3.3), including the Figure 1A legend.
3. Add the X-chromosome read test to a tracked script with a tracked output table, cite it in the Cluster 3 paragraph, and relabel the Tier 2 outcomes (Section 3.4).
4. Add PCA0247 to the Rumin paragraph, or soften the masking explanation.
5. Apply the corrections in Section 3.5 and the framing points in Section 3.6.
6. Add tracked sources, or remove the values, for the numbers with no tracked origin.
7. Extend `verify.py` with assertions on the simulation's expected sharing and on the counts in Section 3.3.
