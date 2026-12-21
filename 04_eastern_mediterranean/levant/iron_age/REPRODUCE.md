# Reproducing the Iron Age extension

The [primary design](DESIGN.md) was recorded in `2ba27e9` before
genotype scoring. After seeing the Noratus discrepancy, `db07dda`
specified the check using the second capture. No joint count combines
the two Noratus captures. The earlier network and family results at
`dac05b3` are fixed inputs.

## Check the saved tables

Use a complete checkout. Run from this directory with Python 3.11 or later.
The offline verifier uses the standard library. It checks the prior
source hashes, candidate census, date bands, case and control counts,
repeat hashes and marker calls. It reuses the [regional verifier](../../../20_middle_east/verify.py)
to check masks, thresholds, matched draw sizes and recurrent windows.
It reconstructs the summaries from the stored measurements.

```sh
python3 -B -S verify.py
```

The [input manifest](outputs/inputs.tsv) identifies the four public
[Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW)
files, regional rosters, network, software, publication supplements,
tree and alignment bytes. Set the following locations for full replay.

* `ARCHIVE` holds the four public files. `BUILDER` is [Genetic Network
  Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
  at `9918977b19a82bdccd97ec60a1e3246dcb81660a`.
* `REGISTRY` is the [registry checkout](https://github.com/dgoldman0/genetic-networks/tree/db621d653eb82f1f3ef45e6b874148350d1ee1e1)
  with the saved `releases/ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175`
  directory and the two hashed registry modules. The code checks the
  release manifest, 52 Lake Sevan identities and their 146 intervals.
  Five people shared by the main panels count once each.
* `S1` is the previously checked [Agranat-Tamir et al. Table S1](../bronze_age/REPRODUCE.md)
  workbook and `ARC` is the [Southern Arc Data S1](../../../14_south_caucasus/lake_sevan/README.md)
  workbook. The source check reads cells A, C and Z of row 117 for
  I18481. Field Z retains the published I1c1a assignment.

## Replay the maternal comparison

With curl and pysam available, the following downloads about 30 MB
including the pinned tree. We used pysam 0.23.3. The [saved archive
reports](outputs/source) connect the accessions, specimen identifiers,
library names and file digests. Both complete alignments match the
European Nucleotide Archive MD5 checksums. The second Noratus analysis
uses the complete index and two precise ranges of the nuclear capture,
recorded separately with SHA-256. The full 589,042,465-byte file was
not fetched. The reconstructed mitochondrial interval contains exactly
the 84,889 records in the index.

```sh
set -eu
mkdir -p work
run=$(mktemp -d work/iron.XXXXXX)
python3 -B fetch_mt.py --folder "$run/data"
python3 -B verify.py --archive "$ARCHIVE" --builder "$BUILDER" --registry "$REGISTRY" \
  --folder "$run/data" --tree "$run/data/mt.xml" --table_s1 "$S1" --arc "$ARC"
python3 -B maternal.py --folder "$run/data" --tree "$run/data/mt.xml" --out "$run/mt"
python3 -B maternal.py --folder "$run/data" --tree "$run/data/mt.xml" --out "$run/repeat" --reverse
diff -qr "$run/mt" "$run/repeat"
```

The verifier counts the eight target sites again with a separate pileup
and reruns the primary code. Reverse mode reverses reads at each start.
[Site counts](outputs/mt_sites.tsv) list forward and reverse support in
that order. `spanning` precedes the quality filters. `untrimmed` already
requires mapping and base quality 30. The two trim columns discard
three or five bases at each end. `robust` requires the same qualifying
base under both trims. The 455 insertion is scored between flanks at
450 and 456 to allow equivalent alignments within the run of T bases.
The marker field preserves the source XML notation. `target` gives the
interpreted base, including the reversion to C at 16311.

We compared actual query bases in one-based coordinates against
[NC_012920.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1). The
alignment references differ at [these positions](outputs/mt_reference.tsv)
according to the MD tags. None of the eight diagnostic substitutions
falls at such a difference. The analysis excludes 3107, the ambiguous
base in the reference, and positions where the alignment reference
was masked. [Coverage](outputs/mt_summary.tsv) counts substitutions
and excludes the insertion. The [shared sites](outputs/mt_shared.tsv)
compare the infant with the dedicated mitochondrial capture only.

## Replay the direct genetic comparisons

Use the [regional environment](../../../14_south_caucasus/armenia/REPRODUCE.md#repeating-the-measurements)
with NumPy, a C++ compiler and Zstandard. Run sequentially, continuing
with the same fresh `run` directory. The original full scans took 93.7
and 98.8 seconds. The second reverses panel and scoring order.

```sh
python3 -B -S iron.py --archive "$ARCHIVE" --out "$run/prep"
python3 -B -S extend.py --registry "$REGISTRY" --builder "$BUILDER" \
  --src "$run/prep" --out "$run/network"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B measure_iron.py --archive "$ARCHIVE" --people "$run/prep/people.tsv" \
  --out "$run/main" --workers 10
nice -n 15 python3 -B measure_iron.py --archive "$ARCHIVE" --people "$run/prep/people.tsv" \
  --out "$run/reverse" --workers 7 --reverse
python3 -B -S results_iron.py --prep "$run/prep" --network "$run/network" \
  --registry "$REGISTRY" --folder "$run/data" --table "$S1" --main "$run/main" \
  --reverse "$run/reverse" --mt "$run/mt" --mt_replay "$run/repeat" --out "$run/result"
diff -qr outputs "$run/result"
```

The 73-person local fit supplies the ten pairs within the additions
and 340 against the earlier Levantine sample. The four wider fits include
the 121 Armenians plus the five additions and one outside panel, for
206, 263, 246 and 499 people respectively. The [plan](outputs/plan.tsv)
assigns the primary fit. The [review](outputs/review.tsv) and
[alternate fits](outputs/sensitivity.tsv) retain raw mismatch fractions,
standardized deficits and independent genome-wide and repeated-window
decisions. `wider` applies the lower exploratory threshold. `NA` identifies
an unavailable measurement. [Controls](outputs/controls.tsv) include
the two held family comparisons separately in each wider fit.

The [measurements](outputs/measurements) preserve per-chromosome identity
medians, every requested or held identity result, full identity table
digests and omitted-chromosome checks. The five fits repeated 212,582
identity checks across 22 autosomes. All alerts concerned the
[previously reviewed families](../../../24_beniamin_noratus/merged/DESIGN.md#identity-review-before-genetic-scoring).
Chromosome 18 remained outside scoring. [Replay hashes](outputs/replay.tsv)
cover the 35 genetic measurement tables and six mitochondrial tables.
The [lineage comparisons](outputs/branches.tsv) retain missing calls
and flags. Exact and nested matches are separate. The standalone
[85-person file](outputs/mediterranean.jsonl) has a distinct name so
the registry continues to use its existing primary source.
