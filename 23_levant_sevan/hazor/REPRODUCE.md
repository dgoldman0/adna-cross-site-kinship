# Reproducing the Hazor and Megiddo comparison

Run the commands from this directory in the full checkout using Python
3.11 or later. The [design](DESIGN.md) and [panel](outputs/panel.tsv)
were fixed at `fbb1ce2` before new read measurements. The supplementary
FTD267–270 comparison was specified at `0fa0daa` after the wider search.

## Offline verification

```sh
python3 -B verify.py
```

This uses the standard library. It checks the earlier input hashes,
the [eight file assignments](outputs/people.tsv), allele counts, observed
fragment boundaries at the named tests, overlaps between searches and
the eight [replay digests](outputs/replay.tsv). It regenerates the
placement, pair and search summaries in a temporary directory.

The [identity checks](../outputs/identity_check.tsv) against the public
autosomal genotypes identify the Megiddo brothers by library. The
accessions are ERR4174034 for I10769 and ERR4174112 for I10770 despite
their submitted filenames. The two files named after the brothers
remain excluded. The [parent analysis](../REPRODUCE.md) describes how
to repeat the identity test. Each of the 15 pairs among the six men in
that analysis passed the duplicate checks across 22 autosomes. The
additional comparisons are I7003 from Yehud and I20695 from Zaflah on
Soqotra, both assigned J-M205 in [Study 21](../../21_lineage_branches/README.md).

## References and annotations

Use the URLs, sizes and SHA-256 digests in the [input manifest](outputs/inputs.tsv).
Put the first five compressed files under `work/refs` and the two
Yleaf files under `../../21_lineage_branches/work/refs`. The references
include the UCSC hg19 Y chromosome, segmental duplications and both
directions of the chain between hg19 and hg38. Positions in the
outputs are one-based GRCh37 unless labeled `pos38`. All 11 [named
targets](outputs/named.tsv) return to their starting coordinates on
conversion in both directions.

The [YBrowse variant file](https://ybrowse.org/gbrowse2/gff/snps_hg38.vcf.gz)
dated 21 December 2026 supplies names and allele directions. YBrowse
catalogue excerpts and their coordinate conversions retain the source
attribution and license, CC-BY-SA, Thomas Krahn, YSEQ (2022). The
[substitution table](outputs/substitutions.tsv) includes other changes
at the same positions. Only the specified change has `test=1`.

```sh
python3 -B verify.py --reference
```

This additionally rebuilds the reference manifest, marker panel and
named substitutions. The public variant file changes over time. Use
the frozen replay below if the original file is unavailable. A different
download cannot verify the historical annotation step.

## Recounting public DNA fragments

The alignment inputs total 378,053,752 bytes. Use curl and a filesystem
supporting sparse files. The following retrieves just the 40 [Y input
files or ranges](../outputs/y_inputs.tsv) and two complete [comparison
files](../../21_lineage_branches/outputs/read_inputs.tsv). Existing files
must match their digests.

```sh
python3 -B - <<'PY'
from pathlib import Path
from panel import DEST, OLD, read
from fetch import obtain, requests

data = Path("work/alignments")
controls = Path("work/controls")
for folder in (data, controls):
    folder.mkdir(parents=True, exist_ok=True)
selected = {r["file"] for r in read(DEST / "y_inputs.tsv")}
for r in requests():
    if r["file"] in selected:
        obtain(data, r)
for r in read(OLD / "read_inputs.tsv"):
    if r["input_id"] in {"ERR4174040.bam", "ERR12657891.bam"}:
        n = int(r["size_bytes"])
        obtain(controls, dict(file=r["input_id"], url=r["public_source_accession"],
                              first=0, last=n-1, total=n, sha256=r["sha256"]))
PY
```

The read replay used NumPy 2.5.5 and pysam 0.24.1. Each pass verifies
the read groups, original Y record totals and previous counts at 97
positions per Study 23 man and 127 per J-M205 man. The first command
rebuilds the annotations for the exploratory search. The second reads
the men in reverse order, reuses the archived annotations and requires
only `chrY.fa.gz` among the external references.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
nice -n 15 python3 -B replay.py --data work/alignments --controls work/controls
nice -n 15 python3 -B replay.py --data work/alignments --controls work/controls --reverse --frozen
```

The complete replay reproduced eight files in 28.8 seconds. The
reverse replay verified both frozen tables and reproduced the other
six in 25.5 seconds. Both use temporary output directories.

## Reading the tables

The [panel counts](outputs/observations.tsv) retain every observation
and all named tests, including missing calls. Other absent rows have
no qualifying fragments. In the [named counts](outputs/named_counts.tsv)
`A9/6` means nine fragments carry A and six meet the ten-base margin.
Two dots mean no accepted call. The [fragment audit](outputs/fragments.tsv)
includes rejected observations with the first failed criterion.

The [placement checks](outputs/placements.tsv) preserve unanimous
primary calls only. The ten-base comparison drops a site when no
interior fragment survives. To require replication in that comparison,
we subtract one distinct boundary pair per removed fragment and require
at least two pairs left. This gives a conservative lower bound when
fragments share boundaries. The Yleaf-only comparison omits external
branch assignments. A blank placement coded `..` means the evidence
threshold was unmet in the tested part of the tree.

The [wider search](outputs/opportunities.tsv) counts every pair and
the trio independently. The [candidate list](outputs/search.tsv)
counts each physical position once. The group names identify who
shares the focal base. A third person may have a different base or lack
coverage. The [annotations](outputs/annotations.tsv) leave direction
unresolved if catalogues give multiple possible changes. The separate
[Lake Sevan comparison](outputs/comparison_markers.tsv) uses the exact
substitutions registered for that check.
