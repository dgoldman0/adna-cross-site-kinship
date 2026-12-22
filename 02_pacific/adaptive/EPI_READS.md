# What the Epi capture reads show

**The two men look more alike in the selected stretches than elsewhere on the same chromosomes. Their genotypes repeatedly conflict with sharing one uninterrupted chromosome copy across any of the four stretches.** The [location rule](../../03_adaptive_kinship/LOCATION.md) still gave them segment support in a diagnostic test. The full adaptive screen excluded the pair, whose closest date bounds are 960 years apart.

## Where do the genotypes disagree?

At a position with two possible alleles, two people sharing a chromosome copy should have at least one allele in common, barring mutation or error. In the two original stretches we found 120 positions where both copies in one man appeared to carry one allele and both copies in the other man carried the opposite allele. The stricter check required at least ten reads per man, all agreeing within each person, with support from multiple libraries. It retained 57 conflicts, including nine transversions. The reverse selection retained 79, including 18 transversions. These conflicts occurred in 28 of 29 successive intervals of up to five centimorgans (cM).

![Counts of high-depth conflicts on Epi. Every selected stretch contains repeated disagreements, including transversions.](figures/epi_reads.svg)

| Selection | Length | Positions with two confident genotypes | Opposite homozygotes | High-depth conflicts / eligible positions | High-depth conflicts at matched sites / expected |
|---|---:|---:|---:|---:|---:|
| Forward, chromosomes 9 and 13 | 67.01 cM | 5,834 | 120 | 57 / 3,854 | 57 / 59.3 |
| Reverse, chromosomes 4 and 11 | 72.52 cM | 7,799 | 139 | 79 / 5,033 | 79 / 91.6 |

The matched expectations use the rest of each chromosome, with controls available for 3,849 and 5,029 positions respectively. The original stretches had nearly the usual number of strong conflicts. Even among markers the segment model used, 12 positions in the forward stretches and 14 in the reverse stretches showed high-depth conflicts. A shorter shared piece or older population sharing remains possible. The data give little support to treating any full stretch as a recent, intact inheritance.

## Why did the men look similar?

We compared how often a read drawn from each man would disagree. On the original stretches the rate was 10.94% against 12.40% at matched positions. It was also lower in each of nine comparisons pairing a library from one man with a library from the other. Yet all six comparisons of two libraries **from the same person** also gave lower mismatch there. This prompted a [descriptive follow-up](DESIGN.md#descriptive-follow-up-after-the-read-comparison) using the same positions and background comparisons.

| Selection | Matched positions | Mismatch inside / background | Reduction | From lower variation within individuals | Remainder |
|---|---:|---:|---:|---:|---:|
| Forward | 5,818 | 10.94% / 12.40% | 1.46 percentage points | 0.96 points | 0.50 points |
| Reverse | 7,787 | 11.69% / 12.49% | 0.80 percentage points | 0.06 points | 0.74 points |

The [breakdown](outputs/epi_reads/components.tsv) estimates variation within each man from the probability that two different reads drawn from him disagree. We subtract the mean of these two probabilities from between-person mismatch, then compare each term with its matched background. If one allele has fractions *p* and *q* in the two men, the population identity is *p*(1 − *p*) + *q*(1 − *q*) + (*p* − *q*)². We sample without replacement within each man to correct for depth. This separates contributions to the observed rate. It cannot identify the historical cause.

Within-person variation accounts for 66% of the original reduction and 8% of the reverse reduction. The genotype counts show the difference too. In the forward stretches, at least one man carried two different alleles at 976 matched positions, compared with 1,144 expected. Opposite homozygotes numbered 120 against 126 expected. In the reverse stretches, the corresponding counts were 1,482 against 1,509 and 139 against 189. The latter stretches have fewer opposite calls than expected, yet still contain many high-depth conflicts.

The signal extends beyond the particular markers used to select the stretches. In the forward stretches, 1,303 of the 6,838 positions available to the screen contributed to at least one segment run in that direction. Among the other 5,535 positions, 2,294 had confident genotypes and matched controls. Their mismatch rate was 21.22% against 24.28%. The corresponding reverse comparison gave 22.96% against 24.13% at 3,204 positions. These rates are higher than the table above because the screen preferentially retained variable markers. Positions excluded from the screen gave little information, with mismatch below 0.7% inside and outside both sets.

## Did the men share more uncommon alleles than expected?

There was no clear excess. Only one shared allele had a frequency above zero and at most 1% in the other pooled Pacific individuals. The same allele was observed elsewhere in the Vanuatu comparison group. With the broader 5% limit, most shared variants were also seen among those local comparisons.

| Selection | Shared at up to 1% / callable | Shared above 1% through 5% / callable | Shared at up to 5% / sites with either man carrying | Shared after excluding other observed Vanuatu copies / callable |
|---|---:|---:|---:|---:|
| Forward | 1 / 539 | 11 / 689 | 12 / 91 | 1 / 950 |
| Reverse | 0 / 720 | 16 / 921 | 16 / 114 | 4 / 1,288 |

At the 5% limit, the men shared 10 uncommon alleles among 1,215 matched forward sites, compared with 14.5 expected. Two shared observations lacked suitable background sites. The reverse comparison gave 16 among 1,634 matched sites against 19.0 expected. Restricting the comparison to positions where at least one man carried the allele gave nine shared observations against 8.8 expected among 77 matched forward sites and 16 against 17.7 among 105 reverse sites. Both selections had three shared transversions at up to 5%. None remained after the Vanuatu exclusion. Median local coverage was nine of ten people. An allele infrequent in this large, heterogeneous Pacific panel can be common on Epi.

## Reliability of the comparisons

The two public alignments contained 68,684,297 mapped primary autosomal reads in total. Of 896,131 positions with both single-allele archive calls, 442,848 entered the genome-wide score. The [read analysis](outputs/epi_reads/quality.tsv) considered all eligible positions, including sites missing from those single-allele comparisons. It gave 380,303 confident genotype pairs across the autosomes. Confident homozygotes matched the archive allele at 99.67% of comparable positions for I4096 and 99.71% for I4106.

All nine between-person library comparisons showed lower mismatch in each set as a whole, including when restricted to transversions. With only the partially treated third library of each man, the original stretches gave 11.54% against 12.93% and the reverse stretches 11.77% against 12.77%. The [within-person checks](outputs/epi_reads/controls.tsv) found five opposite homozygote calls across 676,482 paired library observations. None of 306,451 within-person observations with ten reads in each library gave an opposite unanimous result. These counts reuse sites. The three libraries per man share an extraction, so they check technical consistency and cannot provide independent samples.

Both alignments and indexes passed their archive checksums. Independent [indexed recounts](outputs/epi_reads/recounts.tsv) agreed exactly at 480 positions per man in four windows of 250,000 bases each. The first run took 26.5 seconds after download. A repeat adding the mismatch breakdown reproduced all 11 original tables byte for byte.

## Data and measurements

The [registered analysis](DESIGN.md#epi-alignment-analysis) uses the same two individuals and date ranges as the [original case](EPI.md). The first man, I4096, was buried at Burumbe in 580–710 CE. The second, I4106, was buried at Wam Bay in 1670–1950 CE. [Lipson and colleagues](https://doi.org/10.1016/j.cub.2018.02.051) describe the samples and their capture libraries. We used the combined alignments [ERR2307912](https://www.ebi.ac.uk/ena/browser/view/ERR2307912) and [ERR2307917](https://www.ebi.ac.uk/ena/browser/view/ERR2307917) from the European Nucleotide Archive. The [input manifest](outputs/epi_reads/inputs.tsv) records the archive checksums and SHA-256 hashes. The [pooled panel inputs](outputs/pacific/sources.tsv) include the marker map from [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). An additional release of the same library would count the same material twice.

**Reads and genotypes.** We used the 1,229,976 unique biallelic autosomal positions left after the existing masks. Raw coverage counts mapped primary reads with a base at the position. We excluded duplicates, quality failures and bases within five positions of either end. Mapping and base quality had to be available and at least 30. [Per-library counts](outputs/epi_reads/libraries.tsv) distinguish the two panel alleles from other bases. Genotypes use reads supporting one of the two alleles. For the two homozygotes we used probabilities of 0.99 and 0.01, reversed for the other allele, and 0.5 for each allele of a heterozygote. We required six reads and a likelihood at least 20 times the next best under equal prior weights. The model treats reads as independent. Damage, alignment errors, uneven capture and failure to sample one copy can still create apparent conflicts.

**High-depth check.** For a position to enter the denominator each man needed a confident genotype, at least ten reads and at least two libraries with two or more reads each. A conflict counted only if every passing base within each man agreed and the men carried opposite alleles. A third observed base disqualified that conflict. [Coverage](outputs/epi_reads/coverage.tsv) includes each interval, its chromosome remainder, the rest of the genome and all autosomes. The [five-centimorgan counts](outputs/epi_reads/bins.tsv) start at each intersection's left boundary.

**Background.** A comparison of reads estimates how often one randomly drawn read per person would give different alleles, weighting each position equally. The [pooled contrasts](outputs/epi_reads/contrasts.tsv) require two confident genotypes. The [library comparisons](outputs/epi_reads/replication.tsv) require one passing panel base in each library. For each focal site we averaged the outcome over sites outside its stretch on the same chromosome, matching transversion status, use in the genome-wide score, allele frequency and the depth in each sample. Depth groups were 1, 2, 3–5, 6–9, 10–14 and 15 or more reads. Frequency groups separated zero, up to 0.5%, up to 1%, then increments of one percentage point to 5% and five percentage points to 50%. We omitted sites with no comparable background from both matched rates. The tables give both raw and matched denominators. A control position can contribute many times.

**Uncommon variants.** Frequencies come from the other 300 primary individuals, with at least 100 observed at each eligible position. We count a carrier only if at least two libraries support the less frequent allele and the confident genotype includes it. The [co-carriage table](outputs/epi_reads/uncommon.tsv) gives counts per callable position and conditional on at least one carrier. We repeated both comparisons after excluding positions where any of the ten other Vanuatu individuals without a damage flag carried the allele in the archive. Their incomplete single-allele observations provide a weak check on local frequency. The panel covers selected variants. Linked positions, reuse of the original reads, population history and selection of the intervals limit inference.

## Variation within each person

The five screening matrices record one allele per observed site. The [pair table](../../03_adaptive_kinship/outputs/background/pairs.tsv) gives differences between people and the corresponding background mean for each marker panel. Direct estimates of variation within people require additional observations. We had [public alignment data](outputs/epi_reads/inputs.tsv) for the Epi pair, I4096 and I4106. The ranking uses the archive calls alone. The read counts supply a separate check.

| Positions with confident genotypes in both men | Sites | Between men | Within I4096 | Within I4106 | Between minus average within |
|---|---:|---:|---:|---:|---:|
| Autosomes | 380,303 | 12.87% | 6.87% | 6.68% | 6.10% |
| Original two stretches | 5,834 | 10.96% | 6.11% | 5.46% | 5.17% |
| Remaining positions | 374,469 | 12.90% | 6.88% | 6.70% | 6.11% |

The [read table](../../03_adaptive_kinship/outputs/background/reads.tsv) gives mismatch probabilities on the same sites, including transversion results. Between people, draw one read independently from each. Within a person, draw two different reads without replacement. The original stretches show less variation by both measures. These raw averages use every qualifying position. The matched analysis above compared matched positions and found repeated high-depth conflicts with an intact shared copy. Here the Epi pair had four matched comparisons, 11.60 cM of average recurrent length and six votes. The automatic procedure cannot assign a reliable background rank to this pair.

## Reproduction

Run the [regional comparison](../../03_adaptive_kinship/REGIONAL.md#reproduction-and-records) and [Epi analysis](EPI.md) first. Use Python 3.11 or later with NumPy, SciPy and pysam (tested with 0.24.1), GCC and G++. The downloader uses four resumable byte-range requests, checks the archive MD5 values and keeps partial files in the ignored working directory. Allow about 7.5 GB of storage for files and checkpoints, including 3.73 GB of public alignment and index data. The analysis streams the alignments through the HTSlib bundled with pysam. Only summary tables and the figure are needed for the standalone verification.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B epi_download.py
nice -n 15 python3 -B epi_reads.py --snp "$map"
python3 -B epi_reads_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```

### Optional transfer of complete alignments with Globus

The [ENA download guide](https://ena-docs.readthedocs.io/en/latest/retrieval/file-download.html#using-globus)
links the EMBL-EBI Public Data collection. The [batch generator](ena_globus.py)
maps each run URL in the [Epi inventory](outputs/epi_reads/inputs.tsv) to
its collection path under `/vol1/run/`. It includes the archive MD5 for
each of the four files, totaling 3,725,805,257 bytes. The same format
works for the Saipan and Marianas inventories. Keep the range downloader
for studies that require only part of an alignment.

Use the [Globus CLI](https://docs.globus.org/cli/reference/transfer/) with
a connected, private destination collection. Limit its writable paths to
the public download directory and disable sharing. Set `DEST_ID` to the
destination collection identifier and `DEST_DIR` to an empty directory
on that collection. The example assumes the CLI runs on the receiving
computer and the collection uses its absolute filesystem paths.

```sh
set -e
manifest=outputs/epi_reads/inputs.tsv
source_id=$(python3 -B ena_globus.py collection)
mkdir -p work
python3 -B ena_globus.py batch "$manifest" > work/epi.batch
task=$(globus transfer "$source_id" "${DEST_ID:?}:${DEST_DIR:?}/" \
    --batch work/epi.batch --verify-checksum --label "Epi public alignments PRJEB24938" \
    --jmespath task_id --format UNIX)
echo "$task"
globus task wait --polling-interval 30 --timeout 3600 "$task"
python3 -B ena_globus.py verify "$manifest" "$DEST_DIR"
```

If the one-hour wait expires or the terminal disconnects, use `globus task show` with the
printed task identifier before submitting another transfer. Keep the
receiving client online. Check the final byte counts, MD5 and SHA-256
with the verification command above. The analysis reads from
`work/epi_reads`. A transfer into a different directory leaves the study
inputs and any existing partial downloads intact.
