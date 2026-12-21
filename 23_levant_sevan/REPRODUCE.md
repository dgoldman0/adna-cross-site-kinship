# Reproducing Study 23

Use Python 3.11 or later from this directory in the complete checkout.
The [design](DESIGN.md) records the public genotype screen at
`b74ef67`, the supplementary Y comparison at `c6408ff` after the
genotype screen and the file identity amendment at `b967974` after
inspecting read group headers. The ten-base end check and the
within-Levant comparison with Hazor followed inspection of the Y counts.

## Offline checks

```sh
python3 -B verify.py
```

This command uses the standard library. It rebuilds the roster, plan,
timing, comparison groups, same-site alternatives and counts from the
retained data. It checks the 39,903 identity decisions, all three
genome-wide analyses, marker draws, interval votes and residual
mismatch, five file assignments, Y site counts and the
[earlier Hazor comparisons](outputs/hazor.tsv). It checks hashes for
[15 genotype tables](outputs/replay.tsv) and [10 sequencing
tables](outputs/read_replay.tsv) that matched on replay. With both
Y reference files available at the location below, it also regenerates
the paths and 97 candidate positions.

The [plan](outputs/plan.tsv) uses sorted master IDs in columns `a` and
`b`. Use `west_or_first` and `lake_or_second` for geographic orientation.
In [focus.tsv](outputs/focus.tsv), rank 1 has the greatest mismatch
deficit score among all scored Bronze Age pairs for that fit. All
scored pairs enter the descriptive ranks and [same-site
comparisons](outputs/replacements.tsv) before any requirement that
excess sharing favor both alleles. The decision rules retain that
requirement. The broader regional fit changes both the people and
the eligible marker set. The [common windows](outputs/common_windows.tsv)
give one highest minimum vote count per chromosome for the same
12-centimorgan interval across all three fits. The residual counts
in each fit's windows file exclude its selected chromosome at fixed
expectations.

## Repeating the genome-wide measurements

Set `PUBLIC` to the directory holding the first four
[manifest entries](outputs/inputs.tsv) from the
[Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW).
Use Linux, NumPy, SciPy, GCC, a C++17 compiler and zstdcat. The replay
used NumPy 2.5.5 and SciPy 1.18.1. The code uses the scanner in
[Study 20](../20_middle_east/REPRODUCE.md) and checks its repository
dependencies. All measurement commands below require fresh output
directories. Run sequentially.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
nice -n 15 python3 -B -u run.py --archive "$PUBLIC" --workers 12 --out work/forward
nice -n 15 python3 -B -u run.py --archive "$PUBLIC" --workers 9 --reverse --out work/repeat
diff -qr work/forward work/repeat
for file in work/forward/*.tsv
do
    cmp "$file" "outputs/$(basename "$file")"
done
```

These passes took 53.4 and 58.7 seconds respectively, including input
checks and extraction. The two 120-person fits use 527,700 and 511,618
markers. The 283-person fit uses 672,332. All six training and validation
records in the last fit match the earlier regional study.

## Repeating the public read measurements

Use curl and pysam, version 0.24.1 in this study. Save `y.json` and
`markers.txt` from the public URLs in the [Study 21 reference
manifest](../21_lineage_branches/outputs/inputs.tsv) under
`../21_lineage_branches/work/refs`. Their SHA-256 digests are checked
before marker extraction. The [original submission list](outputs/alignments.tsv)
and [alternative read groups](outputs/extra.tsv) give the accession,
URL, size and whole-file MD5 from the European Nucleotide Archive
projects [PRJEB37057](https://www.ebi.ac.uk/ena/browser/view/PRJEB37057),
[PRJEB54831](https://www.ebi.ac.uk/ena/browser/view/PRJEB54831) and
[PRJEB9021](https://www.ebi.ac.uk/ena/browser/view/PRJEB9021).

The [autosomal](outputs/autosomal_inputs.tsv) and [Y](outputs/y_inputs.tsv)
byte manifests together specify 42 distinct files or inclusive ranges
totaling 174,340,986 bytes. The retrieval command requests just those
bytes and checks each SHA-256. The original retrieval included two
complete files subsequently excluded from the Y analysis, two complete
indexes and ranges of six alignments. For partial files, the retained
digests apply only to the specified bytes. Use a filesystem supporting
sparse files for the temporary alignment views.

```sh
python3 -B fetch.py --data work/alignments
for pass in 1 2
do
    nice -n 15 python3 -B specimens.py --archive "$PUBLIC" --data work/alignments \
        --out "work/identities$pass"
    nice -n 15 python3 -B markers.py --data work/alignments --identity "work/identities$pass" \
        --refs ../21_lineage_branches/work/refs --out "work/reads$pass"
done
diff -qr work/identities1 work/identities2
diff -qr work/reads1 work/reads2
for file in work/identities1/*.tsv work/reads1/*.tsv
do
    cmp "$file" "outputs/$(basename "$file")"
done
```

The identity script reads records starting in compressed blocks before
byte 2,500,000. The library may warn that an autosomal prefix lacks a
file-end marker. Three million bytes were fetched for each such prefix.
Whole-file and suffix checks enforce their respective boundaries
separately. For the two indexed alignments, the recovered number of
Y records must match the index. For the other four, the script locates
a complete compressed block, checks four consecutive record boundaries,
then requires a mapped record before Y, sorted records through the end
and an intact end marker. The [profiles](outputs/y_profiles.tsv) give
counts before and after read filtering. Eligible observations need base
quality at least 30, mapping quality 30–254, at least three bases to
each end and no exclusion flags as specified in the design.

The [marker matrix](outputs/y_matrix.tsv) lists the 30 positions with
at least one call. A cell such as `A4` indicates four fragment names
supporting A. Two dots denote absence of a qualifying call. The
[complete counts](outputs/y_calls.tsv) include all missing sites,
marker aliases, strand-independent alignment boundary counts and the
extra check at least ten bases from either end. The latter counts each
fragment once when at least one qualifying observation meets the greater
distance. The [tree comparison](outputs/y_branches.tsv) uses the union
of the six paths for every individual. After retrieval the identity
replay took 8.3 seconds and the two Y passes took 2.6 and 2.4 seconds.
