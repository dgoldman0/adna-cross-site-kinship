# Checking the Northern Song comparison

Run from this directory. The offline check requires only the Python
standard library and the complete study repository.

```sh
python3 -B -S verify.py
```

The [verifier](verify.py) checks source identities and reconstructs
the calendar and all 1,526 pair classifications from the recorded
paths and coverage. It checks the marker counts at each trim and
applies the control thresholds again. The initial design is in
`dca16c3`. The read checks in `759571e` and `a1c244e` followed inspection of
the broad labels and preceded examination of the corresponding bases.

## Full replay of the maternal comparison

Use Python 3.11 or later with pysam (tested with 0.23.3), Git and curl.
Set `TOOL` to a checkout of
[Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
and `RELEASE` to the named [registry release](https://github.com/dgoldman0/genetic-networks).
The example assumes sibling checkouts. The download step obtains about
33 MB of public reference material, journal supplements, records and
indexed alignment data. It can reuse a verified input directory.

```sh
set -eu
TOOL=../../genetic-network-discovery
RELEASE=../../genetic-networks/releases/ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175
mkdir -p work
run=$(mktemp -d work/check.XXXXXX)
python3 -B -S fetch.py "$run/inputs"
python3 -B -S fetch.py "$run/inputs" --check-only
python3 -B xigao.py --tool "$TOOL" --release "$RELEASE" --folder "$run/inputs" --out "$run/results"
diff -qr outputs "$run/results"
```

[Inputs](outputs/inputs.tsv) records SHA-256, size and accessions or
source revisions. The archive annotation and sample index entries
describe the inputs behind the earlier roster. This replay reads that
roster, the registry, Study 21's reviewed placements and Study 22's
calendar holds. It reads no genome-wide matrix. Files in the input
directory are verified before use. An interrupted download stays on
disk. Preserve partial files and use a fresh folder for a new attempt.

The recorded calculation took 7.9 seconds with the inputs in place.
A replay took 8.2 seconds and reproduced all twelve output tables
byte for byte. The replay used fresh journal tables, tree, reference
sequence, Hungarian run metadata and both Hungarian alignment ranges.
After a repeat download of the index stopped early, we verified the
received prefix and reused the original complete index and Ashkelon
alignment, both checked against ENA. The Ashkelon metadata come from
the earlier archived ENA report. These timings exclude retrieval.

[Xigao selection and comparison](xigao.py) joins Qin et al.'s tables
[S1](https://ars.els-cdn.com/content/image/1-s2.0-S2211124726012015-mmc2.xlsx)
and [S2](https://ars.els-cdn.com/content/image/1-s2.0-S2211124726012015-mmc3.xlsx)
by specimen. The [source kinship rows](outputs/within_site.tsv) include
all comparisons involving either person in
[S4](https://ars.els-cdn.com/content/image/1-s2.0-S2211124726012015-mmc5.xlsx).
The temporary historical panel maps all five sources and the two
queries, with each observation bound to its source. A midpoint is
required by the panel format. The dates in the analysis use the full
intervals. The search checks each label in both directions and keeps
all eligible names for literal comparison. It extends the original
mapping with the two exact node names on [PhyloTree RSRS](https://github.com/genepi/phylotree-rsrs-17/tree/0e79ddf1b78f7a1b81fb5d607bc31a6ddea7b18b)
and checks that every earlier placement survives. The
[reference license](../21_lineage_branches/PHYLOTREE_LICENSE.txt)
applies to the extracted paths. A shared node between separate
descendants is useful for comparing labels but does not qualify as
a nested match.

## Read evidence

[The read check](maternal.py) verifies the ENA run and library IDs,
the complete Ashkelon alignment and the Hungarian alignment index
against the published MD5 digests. The complete Hungarian download
timed out. The independently retrieved index gives the exact boundaries
and read count for the mitochondrial contig. The program checks the
two downloaded byte ranges against their recorded hashes and uses
the index to extract all 2,015 records. It verifies the sample in the
header, reference length and available alignment reference tags.
No calculation uses the incomplete whole file.

The [marker table](outputs/markers.tsv) retains the XML notation in
`marker`. For reversions the resulting nucleotide in `target` follows
the printed [B](https://www.phylotree.org/tree/B.htm) and
[G](https://www.phylotree.org/tree/G.htm) trees. Counts distinguish
missing, single, discordant and repeated observations. The deletion
test compares one or two copies of the nine-base repeat using three
flanking bases at each end. Each substitution is counted by fragment
through aligned coordinates and checked against a separate pileup.
These are two computations on the same reads. The [site controls](outputs/checks.tsv)
assess whether the broad assignments can be checked from those reads.
The [family controls](outputs/controls.tsv) test the search algorithm.
Synthetic reads also checked the intact repeat, both placements of
the deletion, insufficient flanking sequence and low-quality bases.

## Scope of the missing data

The [publication](https://doi.org/10.1016/j.celrep.2026.118122) identifies
[HRA021148](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA021148) as
the source of the trimmed alignments. The archive page repeatedly
returned a browser verification screen. Connections to the HTTPS file
service timed out on both machines and FTP returned no directory listing.
The [Poseidon community catalogue](https://server.poseidon-adna.org/explorer/community-archive)
and an ENA study title search did not identify a corresponding deposit.
These are retrieval limits. A genome-wide run still requires verified
run identities for both graves, the Xigao alignments or equivalent
public genotypes, and the extraction and control checks in the design.
No genotype from another cemetery stands in for either individual.
