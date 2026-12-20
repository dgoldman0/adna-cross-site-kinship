# Evidence for shared inheritance at Anaguan on Saipan

**The DNA reads support several long stretches of shared inheritance between I24591 and I24592.** The clearest is on chromosome 2. The pooled and later Pacific screens each used 20 additional marker selections. Both original calls and all 40 repeats overlapped for 37.05 centimorgans (cM), from 143.43 to 180.48 cM. The two people had no conflicting genotypes at 2,056 confidently called positions there. At the 2,049 positions with suitable comparisons, the expectation from elsewhere on that chromosome was 39.6 conflicts.

A conflict here means that one person appears to carry two copies of one allele and the other person two copies of the other. For example, AA and GG at the same position leave no copy in common. A stretch inherited intact from a common ancestor should have very few such positions. The [Epi Island pair](EPI_READS.md) also showed lower average mismatch in their selected stretches, but had 120 conflicts against 126.2 expected at comparable positions in their original selection. The scarcity of conflicts across several Saipan chromosomes makes a much stronger case for genuine sharing.

These people came from separate burials at the same site. Their date ranges allow kinship but cannot place them in the same generation. The evidence leaves the degree of relationship open. Several ancestral lines in a small population could contribute to the total, and the reads do not show which parental chromosome carries each stretch.

The [subsequent genome-wide reconstruction and pedigree test](PEDIGREE.md) found sharing in the first-cousin range. A direct line across three generations and two more distant connections also fit. The six selected stretches below cover only part of the genome-wide evidence.

## Which stretches hold up?

![All eight bins in the recurrent chromosome 2 stretch have zero high-depth conflicts. The full selections have eight on chromosome 1 and twenty on chromosome 2, with none on the other four chromosomes.](figures/saipan.svg)

The [matched counts](outputs/saipan/contrasts.tsv) compare each selected position with sites on the same chromosome where the pair had similar coverage. “Expected” is a weighted count for this pair outside the selected intervals. High depth requires at least ten reads in each person. The first row is part of the full chromosome 2 selection.

| Region | Comparable positions | Conflicts observed / expected | High-depth positions | High-depth conflicts observed / expected |
|---|---:|---:|---:|---:|
| Chromosome 2, recurrent 37.05 cM | 2,049 | 0 / 39.6 | 804 | 0 / 13.1 |
| All six original stretches, 246.74 cM | 18,771 | 74 / 314.5 | 8,313 | 28 / 133.3 |
| Five stretches excluding chromosome 2 | 11,897 | 33 / 180.0 | 5,320 | 8 / 78.2 |

**The two longest calls include clusters of conflicting genotypes.** The full chromosome 2 call spanned 91.28 cM. All 41 conflicts, including 20 at high depth, lay before the recurrent stretch. On chromosome 1, 26 of 29 conflicts occurred in the last 2.63 cM. On chromosomes 5, 11, 15 and 16 together, just four conflicts occurred against 114.3 expected, and none at high depth against 51.0 expected. The evidence supports several stretches but cannot assign all 246.74 cM to uninterrupted inheritance.

**Transversions and variation within each person.** Restricting the test to transversions, which avoid the most common ancient DNA damage changes, gave zero conflicts against 7.2 expected at 446 matched positions in the recurrent stretch. Across all six stretches there were 13 against 54.3 expected. In the recurrent stretch, the [average mismatch between reads](outputs/saipan/components.tsv) was 5.46% against 10.28% expected. Subtracting the average mismatch between distinct reads within each person left 1.61% against 4.99% expected. Lower variation within the individuals explains only part of the result.

## How much evidence comes from other markers?

Among the 968 matched positions in the recurrent stretch excluded from both genome-wide comparisons, we saw no conflicts and expected none. This restriction supplied no discrimination. Only one site in the stretch gave confident genotypes despite missing an archive call for at least one person, and it had no comparable site elsewhere.

A [supplementary check](DESIGN.md#saipan-supplementary-check-on-marker-selection), specified after seeing those results, used the distinction between screening a pair across its genome and choosing a smaller set of markers to locate shared stretches. We reconstructed the [two original selections and 40 repeated selections](outputs/saipan/selections.tsv). The [omission results](outputs/saipan/placement.tsv) use positions from the genome-wide comparisons that the segment model skipped on both its all-marker and transversion panels.

| Markers omitted by the segment model | Recurrent chromosome 2 stretch | All six stretches |
|---|---:|---:|
| Both original selections | 0 conflicts against 32.2 expected at 872 sites | 58 against 254.0 at 7,683 sites |
| Both originals and every repeat | 0 conflicts against 3.7 expected at 76 sites | 3 against 17.9 at 622 sites |

The smaller set gave no expected high-depth conflicts and had no transversions in the recurrent stretch. It provides limited evidence there. Across all six stretches it gave one high-depth conflict against 6.8 expected. These sites still contributed to the genome-wide comparison. Neither check provides an independent sample.

**Uncommon variants add little on their own.** Across the six stretches the pair shared 15 alleles with frequencies up to 5% among the 300 other Pacific individuals. At 4,318 positions with comparable controls they shared 14 against 3.8 expected. Thirteen of the 15 alleles also appeared in other Saipan individuals. Of the two remaining, one had a comparable control and one did not. Only one shared allele was at or below 1% in the Pacific sample, and it lacked a comparable control. Among the 34 sites where at least one person carried an uncommon allele, just 11 had comparable controls with a carrier. At those 11 sites the pair shared six alleles against 1.3 expected. In the recurrent stretch itself the [uncommon variant counts](outputs/saipan/uncommon.tsv) were one against 1.1 expected. The evidence for this pair comes chiefly from how seldom their two genotypes rule out a shared copy.

## Specimens and sources

[Liu and colleagues](https://doi.org/10.1126/science.abm6536) describe the Anaguan site at Garapan on Saipan. Their [supplementary tables](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip) identify two petrous bones from distinct burials. Table S2 lists I24591 as a woman from M9-B5A (P8364) and I24592 as a man from M9-B1B (P8365). Neither appears in the family list in Table S33 or has a family annotation in the [archive roster](../outputs/pooled/roster.tsv). The [supplement digest](../outputs/inputs.tsv) identifies the version checked. The pooled chromosome mismatch ratios ranged from 0.823 to 1.032, far from the near-uniform 0.50 that would suggest a repeat sample. They share mitochondrial lineage E1a1b, also present in 11 of the 43 other people from this site.

The [Allen Ancient DNA Resource release 66.p1](https://doi.org/10.7910/DVN/FFIDCW) assigns both people to 1300–1800 CE. Table S2 gives 1000–1700 CE for both. Both sources rely on archaeological context. Neither individual has a direct date here. Close kinship is chronologically possible, but centuries could also separate the burials.

The [registered follow-up](DESIGN.md#saipan-read-test-for-i24591-and-i24592) kept all earlier screens fixed. Four pairs outside the known controls met the automatic criterion in both Pacific fits. I24591 and I24592 had the greatest mean length retained across the repeated selections in each fit (162.28 cM pooled, 180.09 cM later). They ranked first against 23 comparison pairs in each. The [screening record](outputs/saipan/screening.tsv) and [input digests](outputs/saipan/sources.tsv) identify the selections. The pooled and later fits reuse the same two people and many of the same markers.

We used the public nuclear capture alignments [ERR9613005](https://www.ebi.ac.uk/ena/browser/view/ERR9613005) and [ERR9613006](https://www.ebi.ac.uk/ena/browser/view/ERR9613006) and their indexes. The [manifest](outputs/saipan/inputs.tsv) gives the archive MD5 checksums and computed SHA-256 hashes. Each person supplied one partially treated library. Combining sequencing lanes increases the number of reads available within each library. It leaves library-specific errors untested.

## How we measured the evidence

* **Genotypes.** At the 1,229,976 unique autosomal panel positions, we used mapped primary reads, excluded duplicates and quality failures, trimmed five bases at each end and required mapping and base qualities of 30 or higher. We used the [Epi likelihood model](EPI_READS.md#data-and-measurements) with a 1% error rate, at least six reads supporting either of the panel alleles per person and a likelihood at least 20 times the next best. For the high-depth comparison both people needed a confident call and at least ten reads. A conflict then required complete agreement within each person on opposite alleles, with no third base. Errors and failure to sample one copy can produce occasional conflicts.
* **Comparison sites.** For each eligible position the expectation is the average for this pair at comparable sites on the same chromosome outside all stretches selected in either original fit. We matched transversion status, use in each genome-wide comparison, frequency among the other 300 people and depth in each person. The frequency and depth bands follow the Epi analysis. We dropped unmatched positions from both sides of each contrast. The [coverage table](outputs/saipan/coverage.tsv) includes the raw counts. The [intervals](outputs/saipan/intervals.tsv) and [five-centimorgan counts](outputs/saipan/bins.tsv) use the original map rounded to hundredths of a centimorgan. Only the final bin includes its right endpoint.
* **Uncommon alleles.** We required observations in at least 100 of the 300 others, a minor allele frequency above zero through 1% or above 1% through 5%, and two or more supporting reads per carrier with a confident genotype. We also tested positions where no other Saipan person carried the minor allele in their available single-allele calls. Across the six stretches, the median position had calls from all 43 other Saipan individuals. Each call samples only one copy, so the restriction cannot establish local absence. These data cover preselected markers.
* **Interpretation.** The comparisons are descriptive. Nearby sites are linked, control sites can be reused and the alignments supplied the original archive calls. A site excluded from both genome-wide comparisons is informative about selection of markers but still comes from the same specimens. The synthetic test checks the direction of the response to a shared chromosome copy. It does not estimate a false positive rate for Saipan.

## Verification and reproduction

Both alignments and indexes matched the archive checksums. From 39,330,523 mapped primary autosomal reads we obtained [confident genotypes](outputs/saipan/quality.tsv) for both people at 247,299 positions. Homozygotes agreed with the archive calls at 99.87% for I24591 and 99.86% for I24592. The indexes finished downloading before the alignments were assembled, which prompted a file age warning. Independent [indexed counts](outputs/saipan/recounts.tsv) in five windows of 250,000 bases each agreed exactly with the sequential count at 633 target positions per person, including 153 on chromosome 2.

Use the Pacific inputs and results of the [background experiment](../../03_adaptive_kinship/BACKGROUND.md#reproduction), with Python 3.11 or later, NumPy, SciPy, pysam (tested with 0.24.1), GCC and G++. The [download script](saipan_download.py) uses four resumable streams. Allow 4.3 GB for the two public alignments, indexes and retained checkpoints. The 2.14 GB transfer took 10 minutes 2 seconds. The complete two-worker analysis took 14 seconds and the single-worker replay 23 seconds. All 14 tables matched byte for byte. The supplementary analysis also reproduced all 12 tables from the initial measurement.

Run from this study directory. The checked-in tables allow `--replay` without rewriting the results. For new output, replace `--replay` with `--out work/saipan-copy` and use an empty directory. The [pilot engine](../../03_adaptive_kinship/METHOD.md) must match the pinned hash. Pass `--pilot path/to/pilot.py` if it is stored separately. The standalone verifier uses only the compact tables and figures and the Python standard library.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B saipan_download.py
nice -n 15 python3 -B saipan.py --snp "$map" --workers 1 --replay
python3 -B saipan_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```
