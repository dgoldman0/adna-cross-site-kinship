# Reproducing the transversion calibration

The [protocol](DESIGN.md) was recorded in `5a40cb3` before scoring the
matched subsets or the new transversion maps. The six-person comparison
at `5919275` supplies the locked inputs, target relationships, family
orders and two earlier sets of scores. The [input manifest](outputs/inputs.tsv)
identifies the archive files and study dependencies. The [measurement
manifest](outputs/code.tsv) identifies the protocol and worker code.

## Verify the saved results

Run these commands in this directory. The first uses only the Python
standard library. The second also requires NumPy and a C++17 compiler.

```sh
python3 -B -S verify.py
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --numerical
```

The [offline verifier](verify.py) checks the [table digests](checksums.sha256),
reconstructs the order of relatives from the five screening chromosomes,
compares scores with the archived experiment, checks marker counts at
each family size and independently recounts the first choices, exclusions
and resolutions. The numerical option runs the [controls](outputs/checks.tsv)
and regenerates all four analysis tables, including the paired resampling
intervals. No genotype files are needed for these checks.

## Repeat the measurements

Use Linux, Python 3.13.18, NumPy 2.5.5 and g++ with C++17. Set `ARCHIVE`
and `RECOVERY` as in the [original study](../REPRODUCE.md#measurement-replay).
These folders hold the public [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
annotation and map, the prepared single-allele panel and identifier key,
and the [Wang et al.](https://doi.org/10.1038/s41586-024-08418-5) archive.
The [worker](measure.py) checks the public source digests before decoding.
It builds the marker maps in memory. Use fresh output directories.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
trial=$(mktemp -d work/calibration.XXXXXXXX)
nice -n 15 python3 -B measure.py --archive "$ARCHIVE" --recovery "$RECOVERY" \
  --workers 12 --out "$trial/outputs"
nice -n 15 python3 -B measure.py --archive "$ARCHIVE" --recovery "$RECOVERY" \
  --workers 6 --audit --out "$trial/audit"
python3 -B verify.py --numerical --audit "$trial/audit"
python3 -B analyze.py "$trial/outputs"
for table in outputs/*.tsv
do
  cmp "$table" "$trial/$table"
done
```

The audit takes draw `16h + (h mod 16)` for history index `h` from zero
through 63. This selects one family per history and 16 per observation map.
The full run took 171 seconds with 12 workers. The audit took 27 seconds
with six workers and reproduced all 2,816 selected fits and 512 random
marker selections exactly. These times exclude transfer and analysis.
The offline summary run used Python 3.13.7 and NumPy 2.3.3.

## The paired simulation

The four [templates](outputs/maps.tsv) must reproduce the original
observations and all 60 original pair audits. Public calls provide the
pattern of available data. Simulated families have known relationships.
The [paired generator](paired.py) keeps the 22 chromosomes of the earlier
experiment in their original order, including the five chromosomes used
only for selection. It appends additional transversion sites from the
17 evaluation chromosomes. Each scoring view then restores physical order
within each chromosome.

The original random stream supplies the starting chromosome copy and
crossover positions for every transmission. At each new site we count
the same crossovers from that starting position. If a site falls beyond
either original endpoint we extend the process from the corresponding
endpoint. An independent stream supplies these extra events, each extra
site's frequency and founder alleles, and the sampled copies and errors
at the extra sites. The worker requires exact reproduction of all original
simulated calls before scoring. All views use the [same joint calculation](../extension/pathmodel.py).

In the [marker table](outputs/panels.tsv) `all` is the reference,
`current` takes transversions from the spaced reference and `first`
applies the same spacing to eligible transversions. The [random selections](outputs/matched.tsv)
use eight streams per family. Each stratum consists of one chromosome
and one of the possible six-person availability patterns. The worker checks
all stratum counts. Its position digests refer to ordered zero-based indices
in the combined map, encoded as little-endian 64-bit integers. Gap summaries
use adjacent positions on the same chromosome, in centimorgans.

## Read the results

Each row of the [fit table](outputs/trials.tsv) gives the best joint log
likelihood ratio for each of four target relationships. The column `left`
is the zero-based start of the observed portion of the chain, `n` its size
and `informative` the number of positions with calls from at least two
people in that view. The [original nominations](../extension/outputs/nominations.tsv)
determine the order for every selection. The eight matched observations
per family size come from different marker subsets of the same simulated
family.

The [analysis](analyze.py) uses the earlier rules for ties and the
two-unit margin. In [outcomes](outputs/outcomes.tsv), `correct` counts
unique correct first choices, `resolved` counts correct choices standing
alone and `false_single` counts wrong choices standing alone. The column
`excluded` also includes any case where several choices remained but
the true one fell outside the margin. The column `degree` merges
grandparent–grandchild and half siblings before choosing a winner.
The [confusion table](outputs/confusion.tsv) retains the leading and
plausible alternatives. Counts for matched subsets average the eight
indicators per family, so they can be fractional.

The [paired differences](outputs/contrasts.tsv) subtract `base` from
`test`. Increased and decreased counts are unweighted changes in the
named indicator. For balanced accuracy the percentage change weights
the four relationships equally. Resampling retains all views and matched
subsets for each family, drawing within 256 fixed history and map groups.
The [decision table](outputs/decisions.tsv) applies the registered tests
to the six-person comparison.
