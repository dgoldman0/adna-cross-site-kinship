# Reproducing the Bronze Age comparison

The [design](DESIGN.md) was registered in `63e2a46`. The [people](outputs/people.tsv), [input hashes](outputs/inputs.tsv), [published controls](outputs/controls.tsv) and [explicit family models](family.py) were frozen in `3a8aed4` before scoring. The 68 Bronze Age assays have region `Bronze`. The historical union has 356 assays, including five with region `panel` from outside the 351-person inventory. The remaining six assays marked `peers` complete the earlier Italian comparison. Only the allele contrasts and identity audit include those six.

## Compact checks

Run from this directory in a checkout of the full repository with Python 3.13. The first command uses the standard library and the retained files. The second also checks the source selection, the publication matches and the network calculation. Set `TOOLS` to a checkout of Genetic Network Discovery at `08acf8cfe1549621cd51083ccb2c7f06ab7cd3c0`, which contains Genetic Kinship 0.2.0. Set `PUBLIC` to the directory of public AADR files and `S1` to the downloaded [sample workbook](https://ars.els-cdn.com/content/image/1-s2.0-S0092867420304876-mmc2.xlsx).

```sh
python3 -B verify.py
python3 -B verify.py --builder "$TOOLS" --raw \
    "$PUBLIC/v66.p1_1240K.aadr.PUB.anno" \
    "$PUBLIC/v66.p1_2M_compatibility.aadr.patch.PUB.ind" "$S1"
```

The checks reconstruct the comparison sets, genome-wide thresholds, transversion checks, repeated-window votes, summaries, joint model rankings, omissions and figure. The optional network replay reconstructs both JSON Lines files, the search results and the suggestion from the recorded family relationships. File hashes identify the [study dependencies](outputs/dependencies.tsv). The archive version, public sources, sizes and input hashes are in [inputs.tsv](outputs/inputs.tsv). The sample workbook column Z identifies the published families. The [publication audit](outputs/publication.tsv) records the first worksheet row numbers, library matches, sex, mitochondrial assignments and the two sets of Y labels. A broader published label can have a more specific archive assignment.

## Genotype replay

Use the public [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) v66.p1 with the 2M compatibility index, marker map and compressed public genotypes listed in the manifest. The analysis needs NumPy, SciPy, GCC, G++ with C++17 support and zstdcat. Use a Linux compute host and separate new output directories. The runner streams the archive and holds the target genotypes in temporary storage. The scoring commands below read the frozen selection and check the hashes of all four public files.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
nice -n 15 python3 -B -u measure.py --archive "$PUBLIC" --builder "$TOOLS" \
    --out work/primary --workers 12
nice -n 15 python3 -B -u measure.py --archive "$PUBLIC" --builder "$TOOLS" \
    --out work/replay --workers 9 --reverse
diff -qr work/primary work/replay
for path in work/primary/*.tsv
do
    cmp "$path" "outputs/$(basename "$path")" || exit 1
done
```

An initial identity check stopped on two older Balkan references with joint observations on only 21 chromosomes, I15498 and I15550. They came from different sites, had distinct library codes and lineages, and their chromosome mismatch profile did not suggest duplication. Their pair remains withheld outside the target comparisons. Both retained their individual reference roles. All target pairs had identity information on 22 chromosomes.

The completed run took 108.5 seconds on 12 workers. The reverse-order run took 124.6 seconds on nine workers. Both times include extraction and the three fit calculations. All [17 measurement tables](outputs/replay.tsv) were byte-identical. These runs test reproducibility on the same host and public data. The local reports and verification are separate from those times.

## Interpreting the tables

* [Local](outputs/local.tsv), [historical](outputs/historical.tsv) and [pooled](outputs/pooled.tsv) tables retain every target pair and any withholding reason. The marker floor was 17 called people locally and 50 in the two larger fits. Roster expansion changes both the background and which markers are usable. The fitted regional scores use three rotations of the autosomes. The 22-chromosome [identity check](outputs/identity.tsv) uses chromosome-specific mismatch medians before the chromosome 18 exclusion.
* In the [review table](outputs/review.tsv), `trigger` marks the genome-wide thresholds. `original` gives the allele and segment disposition. `lead` requires the thresholds and clear allele checks. `stable_lead` also requires a qualifying intersection of the two segment scans and at least 11 votes for one 12-centimorgan window in 20 marker selections. `recurrent` records such windows regardless of the genome-wide thresholds. `wider` uses the exploratory score thresholds in the design. The corresponding draws, fitted backgrounds and fixed-fit chromosome omissions are stored alongside each screen.
* The [summary](outputs/summary.tsv) uses overlapping groups. The [geographic context](outputs/geography.tsv) uses the reported endpoints in signed years, with BCE negative. The date gap is the difference between the nearest endpoints, zero for overlapping ranges. The original release dates remain unchanged, including the archive dates of Venosa and Qornet. Consult the [historical review](../../network/README.md) for the refined dates.
* The [family model](family.py) uses the three observed people in the order I6461, I3707 and I3985. Other letters in that file represent unobserved people. The [maps](outputs/maps.tsv) select transversions before applying 0.05-centimorgan spacing. Both fits use at least 14 reference calls per marker with at least two of each allele and at least two observations from the three tested people. [Scores](outputs/likelihood.tsv) are natural log likelihood ratios against unrelated founders. Zero in the omitted-chromosome column of the [sensitivity table](outputs/omissions.tsv) denotes the complete map after the chromosome 18 exclusion.
* [Allele products and counts](outputs/contrasts.tsv) allow the [individual estimates](outputs/effects.tsv) and [site omissions](outputs/sites.tsv) to be reproduced. The jackknife leaves out one of the 21 autosomes at a time, calculating each site mean from the remaining marker sums and counts. The standard error is the square root of 20/21 times the sum of squared deviations of those 21 results from their mean. For exploratory averages the same chromosome is omitted across all focal people together.
* [The post-screen summaries](followup.py) add two descriptive comparisons. The [common windows](outputs/common_windows.tsv) use the highest minimum vote count across fits on each chromosome, breaking ties by the earliest start, with at least 11 votes in each fit. The [averages](outputs/combined.tsv) give equal weight to each starting person, first across all four and then across the three whose first choices came from Qornet. Neither calculation changes the registered decisions.

The original portable panel remains at [network/outputs/panel.jsonl](../../network/outputs/panel.jsonl). The [supplementary panel](outputs/panel.jsonl) and [family evidence](outputs/evidence.jsonl) share one release digest. The network search uses the original starting roles. The separate three-person search uses all recorded relationships, including those without a qualifying interval. The pedigree calculation uses observations directly and does not take a network ranking as evidence.
