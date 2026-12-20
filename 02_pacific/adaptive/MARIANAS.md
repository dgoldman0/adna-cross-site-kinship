# A possible family connection between Guam and Saipan

A woman buried at Naton Beach on Guam (I24575) and a man buried at Anaguan on Saipan (I24607) ranked first by total sharing in a direct comparison of all 3,375 later Guam–Saipan pairs. The adaptive screen had passed over them in both the pooled and later samples. The burial sites are about 212 km apart.

**The reads support several long stretches of shared inheritance.** The exploratory scan found 15 stretches totalling 336 centimorgans (cM) across ten chromosomes. First cousins once removed and second cousins fit all seven simulation settings. Several more distant connections in the same family history also fit. The data leave the exact relationship and the direction of any travel unresolved.

**The Guam library missed the original identity requirement.** The [registered test](DESIGN.md#guam-and-saipan-read-follow-up-for-i24575-and-i24607) required at least 100,000 comparable homozygous sites and 95% agreement with the archive. I24575 had 94,563 such sites, with 94,425 agreements (99.85%). I24607 had 259,622, with 259,249 agreements (99.86%). The first run stopped at this check. This check counts sites where a person's two copies agree and the archive provides a call. The pedigree test uses a different set of positions. It can use sites with a single passing read per person.

We specified an [additional identity test](DESIGN.md#guam-and-saipan-identity-shortfall-and-exploratory-read-analysis) after observing that shortfall and before examining the pair's read results. On every autosome each library agreed best with its own archive sample among all 120 people. The lowest agreement across the 44 comparisons was 99.76%. The highest agreement with any alternative was 96.70%. The [original outcome](outputs/marianas/quality.tsv) stands. The [chromosome checks](outputs/marianas/identity.tsv) support an exploratory analysis with the original read filters. The inter-island archive rankings use separate, previously available single-allele calls from the same specimens.

![The read scan covers both original intervals and parts of eight more chromosomes. The simulated lengths of several relationships overlap at 336 centimorgans.](figures/marianas.svg)

## Why the screen missed them

The [genome-wide screen](outputs/marianas/screening.tsv) required a mismatch ratio of at most 0.95, an all-marker score of at least 4.43 and a transversion score of at least 2.00. The pooled ratio was 0.9794 and the scores were 2.28 and 1.98. The later ratio was 0.9813 and the scores were 2.17 and 1.73. Both fits showed their lowest mismatch ratios on chromosomes 22 and 15. A [wider diagnostic search](../../03_adaptive_kinship/STABILITY.md) found overlapping stretches there. Their strongest 12 cM windows on chromosome 15 recurred in 3 of 20 marker selections in the pooled sample and 5 of 20 in the later sample. Both fits used the same people.

The direct scan used the [Anaguan model](PEDIGREE.md#how-to-reproduce-the-analysis) across all 22 autosomes without requiring a genome-wide score or a stable 12 cM window. We compared the reconstructed stretches with the earlier regions only after calling them. Both regions fell entirely within longer stretches. Of 336 cM, 64.18 cM lay inside those regions, another 37.32 cM extended beyond their boundaries on the same chromosomes and 234.5 cM fell on eight other chromosomes.

## What the sequencing reads show

If two people inherited a common copy across a stretch, their genotypes should rarely disagree on both copies at once. We counted positions where one person carried two copies of one allele and the other carried two copies of the alternative. We compared those counts with the same pair elsewhere on each chromosome, matching read depth in each person, frequency, marker type and use in each screen. The comparison excludes the union of the two original selections.

| Region common to both selections | Matched positions | Conflicts observed | Expected | High-depth conflicts observed / expected |
|---|---:|---:|---:|---:|
| Chromosome 15, 47.66–88.65 cM | 1,352 | 0 | 16.97 | 0 / 3.04 |
| Chromosome 22, 45.94–69.13 cM | 1,102 | 1 | 18.09 | 0 / 2.38 |
| Both regions | 2,454 | 1 | 35.06 | 0 / 5.42 |

The single conflict was in the last [bin](outputs/marianas/bins.tsv) on chromosome 22. At high depth, 407 matched positions contributed. In each of the two nearly identical 12 cM windows on chromosome 15, 348 matched positions yielded zero conflicts against 4.34 expected. The [full selections](outputs/marianas/intervals.tsv) overlap, so their counts cannot be added. Across the two common regions, subtracting the average [variation within each individual](outputs/marianas/components.tsv) reduced the between-person mismatch from 7.56% to 2.35%. Matched comparisons declined from 10.92% to 4.65%.

Which positions supplied the evidence matters. At 1,084 matched positions that both original segment selections skipped, we observed zero conflicts against 28.96 expected. After excluding markers from all 40 repeats as well, just 68 matched positions remained, with zero against 0.29 expected. The 1,089 matched positions outside both genome-wide screens had zero against zero. The [omission checks](outputs/marianas/placement.tsv) support the original locations beyond the markers that first selected them. Nearly all informative markers had entered at least one repeat.

The [transversion comparison](outputs/marianas/contrasts.tsv) gave one conflict against 0.75 expected at 469 matched sites, too little to distinguish the alternatives on its own. The pair shared three [uncommon alleles](outputs/marianas/uncommon.tsv) on chromosome 22. All three occurred in others from these islands and all exceeded 1% frequency in the wider sample. Two had a site matched for depth and frequency. None had a matched comparison where either person carried the uncommon allele. These observations add little evidence for a particular family.

The [genome-wide scan](outputs/marianas/scans.tsv) used 57,511 positions and found ten stretches of 12 cM or more totalling 286.5 cM. Five shorter stretches brought the total to 336 cM. The longest ran from 47.5 to 107.5 cM on chromosome 15, with no conflicts at 1,905 confident positions. The chromosome 22 stretch spanned 41.5 cM with two conflicts in 1,994 positions. Nine conflicts occurred across 10,804 confident positions in the [15 stretches](outputs/marianas/segments.tsv). Both high-depth conflicts were in a single 8.5 cM stretch on chromosome 4, which warrants caution about that call. These counts describe stretches selected using the reads themselves.

Restricting the genome-wide scan to transversions recovered 142 cM, of which 136 cM overlapped the original read scan. Raising the cost of starting a stretch from 10 to 12 left 336 cM. Lowering it to 8 gave 364 cM. Doubling marker spacing gave 296.5 cM. With all 114 eligible people contributing to frequencies, the scan recovered 328 cM. With representatives from Guam alone it recovered 413.5 cM and with Saipan alone 325 cM. The stretches on chromosomes 15 and 22 persisted across these frequency estimates. The total depends on which people supply the background.

## How unusual is this between the islands?

The [archive scan](outputs/marianas/local.tsv) compared all 75 people from Guam with all 45 from Saipan, using a single allele at each available marker for everyone. We counted the 2,960 pairs involving neither focal family group as background. Of these, 1,427 had more than the focal pair’s 58,758 markers. The largest background total was 125.5 cM. I24575 and I24607 shared 182 cM on this scale, including 56.05 cM within the two original regions. Their [rank](outputs/marianas/ranks.tsv) was first for total length, first for combined overlap and fifth for longest stretch when compared with those 2,960 pairs. For overlap on chromosome 22 alone, nine comparisons exceeded them and one tied. The 336 cM read estimate has a different observation model and cannot be ranked against these totals.

The three largest totals among **all** 3,375 comparisons involved the same Guam woman and three members of the same Saipan family group. This pattern emerged after ranking the archive results.

| Saipan person paired with I24575 | Total length in cM | Rank among all pairs | Overlap with the two regions in cM |
|---|---:|---:|---:|
| I24607 | 182 | 1 | 56.05 |
| I24508 | 170.5 | 2 | 0 |
| I24500 | 140.5 | 3 | 0 |
| I24507 | 110.5 | 14 | 0 |
| I24504 | 71 | 88–91 tied | 0 |

The archive links I24507 to each of the other four Saipan people in the table. The source study identifies I24507 as a second- or third-degree relative of I24607. Their [archive comparison](outputs/marianas/triad.tsv) recovered 882 cM, including 15.84 cM inside the chromosome 15 region. The Guam woman shared no called stretch there with I24507. No interval was common to all three pairwise maps. The other comparisons point to a concentration within this family group but supply no three-way confirmation of the original regions. The comparisons reuse individuals, and selecting a pair for follow-up makes the ranks descriptive.

## How closely might they be related?

We simulated 8,192 pairs for each of [31 family histories](outputs/marianas/transmission.tsv), including a model with only the observed inter-island background. The test uses total length at or above 8 cM, total length and count at or above 12 cM, and the longest stretch. It compares these four measurements jointly. The central 90% ranges below describe just one of those measurements.

| Model | Median total in cM | Central 90% in cM | Fits all seven settings |
|---|---:|---:|---|
| Inter-island background alone | 11 | 0–58.5 | No |
| First cousins | 793 | 560.8–1,052.5 | No |
| First cousins once removed | 392.5 | 222.8–598 | Yes |
| Second cousins | 193.25 | 82–342.5 | Yes |
| Two second-cousin connections | 372.5 | 213–567.7 | Yes |

The primary read comparison retained 15 of 31 models at the registered 5% compatibility threshold. The [seven settings](outputs/marianas/fits.tsv) all gave poor fits to background alone. Only the transversion setting retained first cousins. A fourth- or fifth-degree connection fits consistently, including direct and half relationships at those degrees. The model cannot distinguish one path from several. Among 512 simulated first-cousin-once-removed pairs, 488 also fit two second-cousin connections. In the reverse comparison, 496 of 512 fit. These [overlap counts](outputs/marianas/confusion.tsv) measure separation among simulations. The tail fractions measure compatibility under model assumptions and give no probability that a specific pedigree is true.

The [110 recorded within-island controls](outputs/marianas/matched.tsv) expose further limits. At least one model consistent with the recorded relationship fit 92 pairs using the focal pair's marker set and 95 using each control's own markers. The latter included 6 of 8 identified parent–child pairs, 5 of 6 sibling pairs, 2 of 4 first-degree pairs of unspecified type, 19 of 20 second-degree pairs and 63 of 72 labelled second or third degree. The recorded I24507–I24607 comparison fit the third-degree models. These controls test the single-allele simulations. They cannot calibrate a cross-island read analysis perfectly.

## Specimens, measurements and reproduction

[Liu and colleagues](https://doi.org/10.1126/science.abm6536) report the two petrous bones in [Tables S2 and S38](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip). Table S33 lists the Saipan relationship with I24507. Neither that table nor the [Allen Ancient DNA Resource, release 66.p1](https://doi.org/10.7910/DVN/FFIDCW), lists the two people across the islands as relatives. The [input register](../outputs/inputs.tsv) identifies the supplement and the [specimen records](outputs/marianas/specimens.tsv) give the archive labels and coordinates. Absence from those family lists leaves priority in the wider literature open.

* I24575 is a woman from burial 205 at Naton Beach, P8348, mitochondrial lineage E1a1b. The archive assigns 1200–1650 CE.
* I24607 is a man from burial K6-B18 at Anaguan in Garapan, P8410, mitochondrial lineage E2a. The archive assigns 1300–1650 CE and Y lineage O-BY164485. Table S2 uses O-AM01750 for the Y lineage.

Table S2 gives 1000–1700 CE for both burials. The dates come from archaeological context. The ranges permit contemporaries and also allow centuries of separation. The straight-line distance uses a spherical Earth of radius 6,371 km. The pooled chromosome mismatch ratios range from 0.815 to 1.051, well above the uniform ratio of roughly 0.50 expected from a repeated specimen.

The [alignment manifest](outputs/marianas/inputs.tsv) gives the archive sizes, MD5 checksums and computed SHA-256 hashes of the nuclear capture files and indexes under [ERR9612994](https://www.ebi.ac.uk/ena/browser/view/ERR9612994) and [ERR9610906](https://www.ebi.ac.uk/ena/browser/view/ERR9610906). Both libraries had partial uracil removal. The five sequencing lanes for I24575 and three for I24607 provide one library per person. Library-specific errors therefore remain possible. The [indexed recounts](outputs/marianas/recounts.tsv) agreed with the sequential counts over 857 positions in six windows per person.

We retained the [Saipan read filters](SAIPAN.md#how-we-measured-the-evidence) for the [1,229,976 autosomal sites](outputs/marianas/coverage.tsv). A confident genotype requires six or more reads and a likelihood ratio of at least 20 over the next best genotype. The high-depth check requires at least ten reads and complete agreement within each person for a conflict. We measured uncommon alleles at positions with calls from at least 100 of the other 300 Pacific individuals and a frequency above zero through 5%. Local occurrence uses the 118 other people from the two islands. The median site in this subset of the two intervals had 112 local calls.

The [source manifest](outputs/marianas/sources.tsv) identifies the inputs. We joined recorded and inferred relatives across the full panel before restricting to these islands. Among 25 Guam and 31 Saipan [family groups](outputs/marianas/members.tsv), each contributed its member with the most archive markers unless either tested individual belonged to that group. For the focal pair, 24 Guam and 30 Saipan representatives contributed. The local frequency estimate required at least 14 calls and two copies of each allele. We used the [same likelihoods, spacing and path algorithm](PEDIGREE.md#how-to-reproduce-the-analysis) with minimum length 8 cM. The archive table marks comparisons involving either focal group as `linked` for exclusion from the background. This label describes group membership alone.

For each simulation we drew one inter-island background pair and used its called stretches as a proxy for additional inheritance. The single-allele test keeps that pair's observed scores outside simulated inheritance. The read test simulates at measured depths with independent markers conditional on allele frequencies and inherited copies. Other settings remove the additional sharing, reduce simulated read errors, restrict to transversions or change the cost of starting a stretch. Each comparison uses 4,096 reference and 4,096 calibration simulations. We checked expected transmission fractions and measured how often family histories fit one another. The 2,960 comparisons share people, capture markers can be correlated and background pairs may include other relatives. These comparisons estimate how unusual the sharing looks within this sample. An independent false positive rate and a unique pedigree remain out of reach.

### Commands

Run from this directory after preparing the [Pacific panel and regional results](../../03_adaptive_kinship/BACKGROUND.md#reproduction). Use Python 3.11 or later with NumPy, SciPy, pysam, GCC and G++. The four resumable streams downloaded 1.83 GB in 9 minutes 34 seconds. Allow 3.7 GB including retained checkpoints. The eight-worker analysis took 89 seconds. A ten-worker replay reproduced all 28 tables byte for byte in 77 seconds. The replay checks compact tables without replacing them. For a separate output copy, replace `--replay` with `--out work/marianas-copy` and supply an empty directory. An alternate location for the pinned pilot engine can be supplied with `--pilot`.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B marianas_download.py
nice -n 15 python3 -B marianas.py --snp "$map" --workers 10 --replay
python3 -B marianas_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```
