# Reproducing the five-panel search

Run from this directory with Python 3.11 or later and Git. The search
uses only the standard library and the Discovery source checkout.
The read audit also uses pysam. No search writes to the registry.

## Search one person or family

Set `REGISTRY` and `TOOL` to Git checkouts of
[genetic-networks](https://github.com/dgoldman0/genetic-networks) at
`b970de5902028237a0135a63d09680db84fdc80a` and
[genetic-network-discovery](https://github.com/dgoldman0/genetic-network-discovery)
at `6fea267d29e0b5ea4ea3dc898b70abed4b64f191`. Later checkouts work if
they retain the same release and toolkit code. The comparison tree option
requires the source revision above. It is absent from the 0.8.0 archive.

For sibling checkouts, the following commands start with the Yehud Y
label, repeat the search with literal labels, and review the three men
from Zaflah. Choose a new output directory for each command.

```sh
REGISTRY=../../genetic-networks
TOOL=../../genetic-network-discovery
python3 -B search.py --registry "$REGISTRY" --tool "$TOOL" \
    --start I7003.AG --system Y --out work/yehud-branches
python3 -B search.py --registry "$REGISTRY" --tool "$TOOL" \
    --start I7003.AG --system Y --labels-only --out work/yehud-labels
python3 -B search.py --registry "$REGISTRY" --tool "$TOOL" \
    --trio I20694.AG I20695.AG I20691.AG --system Y --out work/family
python3 -B search.py --registry "$REGISTRY" --tool "$TOOL" \
    --start I24531.AG --system mt --out work/naton-beach
```

Use `--system mt` for mitochondrial DNA or omit the option for both.
For a single start, `--backward` keeps people whose panel mean year is
equal or earlier. In this family two sons have earlier mean years than
their fathers. The family study used the pedigree and date intervals.
The primary comparison allows both directions.

Read `groups.tsv` for matches and `comparisons.tsv` for the basis of
each finding. A common node in the `shared` column can also occur for
separate descendants. Check `finding` before counting a match.
`observations.tsv` retains source names, versions, flags and origins.
`projection.tsv` records the mapped subset. `context.tsv` gives
independent types of evidence for the same people. The trio command
also uses birth constraints and recorded family relationships. A
surviving model reflects these inputs as well as the lineage evidence.

[search.py](search.py) supplies all five source panels, the merged
pedigree and [projection.jsonl](outputs/projection.jsonl) to Discovery.
The same file can be passed as `--projection` to the toolkit's merged
lineage command. Its header binds the panel and deduplicated observations.
If the panel or observations change, rebuild and review the mapping.
The later registry release at `db621d6` moved source paths. Only
`manifest.tsv` and `checksums.tsv` differed from the registered release.

## Checks and reference files

```sh
python3 -B verify.py
python3 -B verify.py --registry "$REGISTRY" --tool "$TOOL" --all
```

The first check reconstructs nested pairs from the stored paths and
checks family controls, time gaps, bases and summaries. The second
recomputes pair tables and compares each person's two Discovery reports
against the direct pair sets. Without `--all`, it checks 29 starts
including the family controls, divergent descendants and identity hold.
The full 1,526 reports took about 100 seconds on one processor.

To reproduce the tree extraction, use the exact public URLs and SHA-256
digests in [inputs.tsv](outputs/inputs.tsv). Place `y.json`, `mt.xml`
and `markers.txt` in `work/refs`. The mitochondrial reference uses the
[upstream MIT license](PHYLOTREE_LICENSE.txt). Use the Soqotra
[workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11009077.1/NIHMS1961394-supplement-Supplementary_Data.xlsx)
and [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11009077.1/NIHMS1961394-supplement-Supplementary_Information.pdf)
from Study 20 as `soqotra.xlsx` and `soqotra.pdf`. The workbook's
Supplementary Data 2, columns A, C, S, T and U, supplies the sample,
skeleton, family and both Y labels. The archive annotation digest comes
from Study 20. The search uses the reviewed registry observations.

```sh
python3 -B verify.py --registry "$REGISTRY" --tool "$TOOL" \
    --refs work/refs --supplement ../20_middle_east/work
```

[prepare.py](prepare.py) retains complete paths to the two roots. It
uses exact names, no aliases and no shortening of exclusions or mutation
suffixes. [compare.py](compare.py) counts unordered pairs once per
system and takes set unions for either system. The [candidate table](outputs/candidates.tsv)
contains every addition by system and the exact regional comparisons.
`measured` marks an existing link in the panel. `family` records the
separate pedigree evidence. [sources.py](sources.py) joins the archived
results to public sample information and earlier regional scores. In
[regional.tsv](outputs/regional.tsv), `repeat` and `near` refer to the
previous study, `outside` means absent from its comparison table, and
`..` means unavailable. Gaps use the nearest ends of the reported date
ranges, with zero for overlap. No additional genetic score was fitted.

## Sequencing audit

[The alignment manifest](outputs/alignments.tsv) and [index manifest](outputs/indexes.tsv)
use submitted files, sizes and MD5 digests from the European Nucleotide
Archive projects [PRJEB37057](https://www.ebi.ac.uk/ena/browser/view/PRJEB37057)
and [PRJEB66485](https://www.ebi.ac.uk/ena/browser/view/PRJEB66485).
Initial whole-file transfers for Soqotra were interrupted. We used the
complete indexed Y interval for all four men. We obtained complete files
for Yehud and the Zaflah father I20695. Their file digests and all four
index digests matched the archive. We have no whole-file checksum
verification for the other three men. Their actual byte ranges and
SHA-256 digests appear in [read_inputs.tsv](outputs/read_inputs.tsv).

Place the complete files for runs ERR4174040 and ERR12657891 in
`work/whole` as `ERR4174040.bam` and `ERR12657891.bam`. With pysam
0.24.1 and curl available, fetch or reuse the indexed intervals and
write the audit in an empty directory.

```sh
mkdir -p work/recount
python3 -B reads.py --whole work/whole --work work --fetch-ranges --out work/recount
python3 -B verify.py --whole work/whole --reads work
```

[ranges.py](ranges.py) verifies each index, reads the alignment header,
and uses the Y reference offsets in the index to select the compressed
blocks. It includes up to 65,536 bytes for the final block. The byte
offsets are zero-based and inclusive. The sparse file used for indexed
reading exists only during the fetch. All four Y record counts equaled
the index counts. A sequential read of the complete I20695 file reproduced
the indexed counts, individual bases and calls. The Yehud header has a
generic sample field. Its read group identifies library S7003.E1.L1.

[reads.py](reads.py) applies the [registered filters](DESIGN.md) to the
Yleaf hg19 substitutions. Sites use one-based coordinates. Marker names
sharing a position, branch and alleles count as one site. We excluded
unknown mapping quality and missing base quality. [bases.tsv](outputs/bases.tsv)
records the retained observations before fragment collapse, with
`from_end` counting bases between the observation and the nearer read
end. The [site table](outputs/y_calls.tsv) counts each fragment name
once per position. [The summary](outputs/marker_summary.tsv) repeats
the counts with transversions only. These are observations from existing
alignments without remapping, a fitted damage model or new haplogroup calls.
