# Two independent Pacific cross-site screens

The [Mariana Islands network](network/README.md) compares all 7,140 pairs among 120 people from Guam and Saipan in the later period. Two pairs on Guam and one on Saipan shared a stretch with a mutual relative across separate marker scans. The [offline explorer](network/outputs/explorer.html) shows the recorded connections and the stretches behind each comparison.

The [adaptive analyses](adaptive/README.md) revisit these samples with a model that estimates background sharing. They include the [period comparison](adaptive/PERIODS.md), [Epi](adaptive/EPI_READS.md), [Saipan](adaptive/SAIPAN.md) and [Guam–Saipan](adaptive/MARIANAS.md) read investigations and the [Saipan pedigree test](adaptive/PEDIGREE.md).

The [pooled follow-up](POOLED.md) tested both periods under a shared calibration. It flagged every later Guam–Saipan pair. The independent screens below remain the primary results.

**Neither period produced a pair with strong segment evidence at sites at least 10 km apart.** The screen flagged six later pairs. The three with the strongest evidence connect two nearby burial locations in Pohnpei. The remaining three cleared the genome-wide screen, but the same scores were common across their populations. These data support no new close-kin assignment.

## Population structure and family evidence

The [pooled calibration](POOLED.md) flagged every one of the 3,375 later Guam–Saipan pairs. Once the [adaptive screen](adaptive/PERIODS.md) accounted for sharing common in the sampled groups, it flagged none of those pairs. Across the pooled Pacific panel it still flagged all 41 testable first- and second-degree archive pairs, but only 41 of 76 in the archive's more distant `2.5d` category. Even when a segment recurred, there were often too few comparable families to judge how unusual it was. Only 38 of 108 known pairs with stable segments had the 19 comparisons needed to resolve a [top 5% rank](../03_adaptive_kinship/BACKGROUND.md).

The [network search](network/README.md) found three within-island pairs that the adaptive screens had passed over. Each shared a stretch with a mutual relative at the same location in all three marker scans. The precise relationships remain open.

In a separate [pedigree test](../08_joint_pedigrees/README.md#what-the-pedigree-calculation-adds) on Saipan, both marker sets favored the documented family of two full brothers and their mother. On Guam the two marker sets favored different family trees. Even after [matching marker availability](../08_joint_pedigrees/moedling/README.md#testing-the-family-structure), the full-marker fit recovered the recorded three-generation structure in Austria and favored siblings on Guam. The contribution of founder history remains unresolved.

## What the screen could test

The [registered design](DESIGN.md) assigns each person by mean year. The two periods have separate marker sets, allele frequencies, reference distributions and candidate lists. The closest means across periods differ by 592 years. No comparison crosses that gap. The screen imposes no further date restriction within a period.

| Mean dates | People | Cross-site pairs | Enough shared markers | Eligible after damage exclusions | Stronger flags | Weaker flags |
|---|---:|---:|---:|---:|---:|---:|
| 1–650 CE | 79 | 2,220 | 1,508 | 1,462 | 0 | 0 |
| 1242–1881 CE, archive coordinates | 223 | 20,457 | 20,314 | 18,460 | 3 | 3 |
| 1242–1881 CE, after location review | 223 | 20,433 | 20,290 | 18,436 | 0 | 3 |
| 1–650 CE, sensitivity check | 79 | 2,220 | 2,058 | 1,946 | 0 | 0 |

The [reviewed counts](outputs/reviewed_summary.tsv) reclassify 24 pairs in the original later run. The sensitivity check reuses the early people and changes only the minimum number of people with a call at each marker. Rows in the table overlap. Each scored pair needed at least 3,000 shared markers, including 600 transversions. A damage-restricted library in either position precluded a flag. Tier 1 requires supporting chromosome segments as well as genome-wide evidence. Tier 2 meets the genome-wide conditions alone. Both require positive evidence for sharing each allele, including in the transversion analysis.

The [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) supplied 53 early and 188 later people. [Feldman et al.](https://doi.org/10.1016/j.cell.2026.07.044) supplied another 26 and 35 through [Poseidon](https://server.poseidon-adna.org/explorer/community-archive/2026_Feldman_Oceania/latest). The date survey included one additional early Sumatran, LMCM1. The [study](https://doi.org/10.1016/j.isci.2026.115974) describes filtering eight libraries down to three. The [HRA012012 deposit](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA012012) contains alignments. We could not verify a released set of filtered calls for this individual.

### Early coverage and the Philippines

Requiring calls in 50 of 79 people retained 22,735 polymorphic markers. Ten people lacked enough overlap with any other person. Among them, Phl534 from Nagsabaran in northern Luzon shared at most 592 markers with any partner. The primary run therefore supplied no test of Philippine kinship.

The prespecified check requiring 20 calls retained 434,900 markers. All 79 people now had a comparison. [Thirty-eight Luzon comparisons](outputs/luzon.tsv) met the unchanged pairwise thresholds, including two of the three Indonesian possibilities. Morotai shared 6,778 markers and Kayoa shared 5,228. The Sumatran from Loyang Ujung shared 530. None of the 38 reached the screen cutoff. The Philippine sample represents one person.

In the primary run, only I4096 from Burumbe in Vanuatu and SIG023 from Sigatoka in Fiji cleared both initial score thresholds. Their mean dates differ by 15 years. They failed the check for sharing both alleles, and the model found no supporting transversion tract.

### Later candidates and site review

[Liu et al., supplement and Tables S2 and S33](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip) identify I7111, I7112 and I7113 as burials on Na Island. The coordinates in Table S2 and the archive place these records about 12.1 km from the Pahndauwas burials at Nan Madol. The [Getty gazetteer point for Na](https://vocab.getty.edu/page/tgn/1008267) puts them approximately 2.1 km apart. Even the most distant mapped [Na shoreline vertex](https://www.openstreetmap.org/way/23708331) is only 3.1 km from that Nan Madol location. The precise burial coordinates remain unknown.

All 24 Na Island–Nan Madol comparisons fall below 10 km on this evidence, including the three Tier 1 pairs, I7112 with I30477 and I30478, and I7113 with I30476. None of those pairs appears in Table S33. The excavation codes paired with I30476–I30479 differ between Table S2 and the archive. The screen retains the archive genetic IDs and dates. Both sources identify the Nan Madol complex. The [distance review](outputs/distance_review.tsv) preserves all changes. None affects a calibration pair, individual baseline or background sampling pool. The pilot queues every eligible pair above the score cutoff independently of its capped queues.

| Remaining Tier 2 pair | Sites | Mean date gap | Gap between reported intervals | Evidence |
|---|---|---:|---:|---|
| I4106 and I4450 | Wam Bay on Epi and Pangpang on Efate, Vanuatu | 75 years | Overlap | The only remaining pair with overlapping dates. The normalized mismatch ratio stays between 0.61 and 0.69 across all 22 chromosomes. |
| I5259 and EFE005 | Mangaliliu and Banana Bay on Efate, Vanuatu | 278 years | 37 years | The only flag spanning publications. The pair shares 24,259 markers, including 4,790 transversions. |
| SIG052 and BOU014 | Sigatoka and Bourewa, Fiji | 409.5 years | 179 years | Feldman Table S1Q classifies this pair as unrelated. Its log likelihood advantage over third degree is 9.418. |

The [2018 Vanuatu supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Vanuatu_published_online_SupM.pdf) and [2020 study](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Vanuatu_2020_published.pdf) distinguish the burial records. Their reported Eretok–Mangaas family connection concerns a different pair. The present two Vanuatu relationships remain unverified. None of the six nominal pairs shares a master or skeletal identifier, has an archive family annotation linking the two people or shows a uniform mismatch ratio near 0.50. The [review table](outputs/candidate_review.tsv) records the sex and lineage evidence, with unknown values retained.

## Why the later scores need caution

Distant reference scores had a standard deviation of 1.05 early and 6.22 late. The later median score for 3,375 Guam–Saipan pairs was 0.53. Among eligible pairs within Vanuatu, Fiji and Pohnpei, all 47, 74 and 24 respectively exceeded both initial cutoffs of 4.43 and 2.0. The three remaining flags all failed the segment-level allele-symmetry check. All three were also drawn into the same-country background sample of 200. The geographic variation in scores makes a single distant reference distribution unreliable for these comparisons. The scores cannot establish a family relationship or its degree.

The pilot's more permissive control rule recovered 13 of 13 testable known relationships early and 114 of 114 late. The full screen thresholds retained 13 and 99 respectively. Only one early control reached Tier 1 at the original marker floor, compared with 12 of 14 testable controls in the sensitivity check. This limits the strength of an early negative result. The two records of the same Sigatoka burial gave a transversion mismatch ratio of 0.501 early and 0.472 in the coverage check. The later panel lacked a same-person control. No raw-read or imputation validation was performed.

## Reproduction and records

Use Python 3.10 or newer, NumPy, GCC and zstd. The [input manifest](outputs/inputs.tsv) identifies the source files and SHA-256 digests. Supply the four public AADR files by basename, the [Feldman workbook](https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008767-mmc4.xlsx) as `FeldmanS1.xlsx`, and the [versioned Poseidon package](https://server.poseidon-adna.org/zip_file/2026_Feldman_Oceania?archive=community-archive&package_version=1.0.0) as `feldman.zip`. For source review, use the workbook and the last five manifest entries. Geography uses the Getty Thesaurus of Geographic Names and © OpenStreetMap contributors, [ODbL](https://www.openstreetmap.org/copyright), way 23708331 version 5.

Run from this directory with the public inputs in `work/`. The first three commands run on the compute host. The last two use only small documents and tables. If the adjacent pilot checkout differs, supply the exact Stage 2 file from revision `b33aee7` with `--pilot`.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 prepare.py work
nice -n 15 python3 screen.py work
nice -n 15 python3 export.py
python3 audit.py work
python3 verify.py
```

* [Roster](outputs/roster.tsv), [marker alignment](outputs/alignment.tsv) and [orientation checks](outputs/orientation.tsv) document the 711,580 matched autosomal positions. The two archives' allele frequencies correlate at 0.890 early and 0.883 late over positions with at least five calls per source.
* [Summary](outputs/summary.tsv), [regional comparisons](outputs/regions.tsv) and [all primary pairs](outputs/pairs.tsv) retain the original geography. Join the pair indices `i` and `j` to the roster's zero-based `idx` within the period. The run `early20` uses the early roster. Empty scores indicate within-site or insufficient-overlap pairs. Tier 0 indicates a scored pair without a flag.
* [Control definitions from Table S1Q](outputs/published_controls.tsv), [individual controls](outputs/controls.tsv) and [control summaries](outputs/checks.tsv) distinguish expected relatives from sampled background pairs. GATE3A and GATE3B are high- and low-coverage distant samples. GATE3C samples distinct sites within the same country. These samples can overlap and can include relatives.
* [Model results](outputs/model.tsv), [nominal flags](outputs/candidates.tsv), [chromosome profiles](outputs/chromosomes.tsv) and [Tier 1 tracts](outputs/tier1_tracts.tsv) retain the screening evidence before site review. The inherited model labels denote thresholds only. The standalone verification checks the saved counts, pair membership, controls and review against the registered rules.
