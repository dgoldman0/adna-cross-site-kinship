# Checking the Chaocheng results

From this directory run the following offline check in the complete
research checkout. It needs only the Python standard library.

```sh
python3 -B -S verify.py
```

[The verifier](verify.py) checks recorded identifiers, the calendar,
the within-site report and the published comparison tables. It reconstructs
every direct comparison from the [saved paths](outputs/paths.tsv) and
[Study 21 coverage](../21_lineage_branches/outputs/coverage.tsv) without
importing Discovery. The original design was recorded in `318ee96`.
The follow-up in `28815c9` documents the exploratory inspection of
the Hasanlu branches and precedes the separate maternal comparison for
the medieval Kalmakareh burial.

## Public inputs

[The manifest](outputs/inputs.tsv) gives the source and SHA-256 digest
for each input. [Qin et al.](https://doi.org/10.1016/j.celrep.2026.118122)
provide Tables S1–S4, S13 and S14. The Iranian data come from
[Amjadi et al.](https://doi.org/10.1038/s41598-025-99743-w), Tables
S1, S3 and S4. The two Allen Ancient DNA Resource entries identify the
sources behind the Study 24 roster. The replay reads that roster and
the pinned registry, without opening a genotype matrix.

On 21 December 2026 the [public study record](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA021148)
listed project PRJCA072578, release date 21 September 2026 and controlled
access through committee HDAC010170. These access fields are a manual
observation. The spreadsheet supplies the samples, runs, assay strategies
and file sizes. The paper describes release of the alignments and
lists no separate processed genotype accession. Searches by title,
accession and group name in public catalogues and web indexes did
not locate an open copy. This search cannot exclude an unindexed release.

For a full replay, place the public **HRA021148.xlsx** metadata export
linked from the study record in `work/inputs`. No sequence file is
needed. [The reader](publication.py) requires matching accessions across
112 individual and 112 run records. New exports carry fresh workbook
timestamps. The reader records the actual file digest and also checks
the content of every data row on both sheets. It sorts each sheet by
accession and hashes the two lists of column-keyed records as compact
JSON with sorted keys. A change to those records stops the run.

Obtain the six public journal workbooks and three lineage reference
files from the manifest, plus the Iranian supplement. The following
commands reuse the corresponding files from Studies 20, 21 and 25
where available and fetch only missing public resources.

```sh
set -eu
mkdir -p work/inputs
python3 -B -S - <<'PY'
import csv, hashlib, pathlib, shutil, subprocess
base = pathlib.Path("work/inputs")
caches = [pathlib.Path(p) for p in [
    "../20_middle_east/work", "../21_lineage_branches/work/refs", "../25_northern_song/work/inputs"]]
with open("outputs/inputs.tsv", newline="") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        name, url = row["input_id"], row["public_source_accession"]
        if not url.startswith("https://") or name.startswith("HRA"):
            continue
        dest = base / name
        if not dest.exists():
            old = next((p / name for p in caches if (p / name).is_file()), None)
            if old:
                shutil.copyfile(old, dest)
            else:
                subprocess.run(["curl", "-fsSL", "--max-time", "90", "-o", dest, url], check=True)
        if hashlib.sha256(dest.read_bytes()).hexdigest() != row["sha256"]:
            raise ValueError(name)
PY
```

## Toolkit replay

Use Python 3.11 or later and Git with sibling checkouts of
[Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
and the [registry](https://github.com/dgoldman0/genetic-networks).
The replay imports the pinned-release checks from Study 25 and the
tree readers from Study 21.

```sh
set -eu
run=$(mktemp -d work/replay.XXXXXX)
python3 -B chaocheng.py --folder work/inputs --tool ../../genetic-network-discovery \
    --release ../../genetic-networks/releases/ac3643e7e47b3d867428e1a0465212121fae27806141b762c2bf128841db6175 \
    --out "$run/results"
diff -ru outputs "$run/results"
```

Replaying the original inputs reproduces all tables byte for byte.
For a newly generated archive export, review any difference on the
raw workbook line of the manifest. The canonical digest and all
result tables must agree.

[The comparison](chaocheng.py) verifies five source mappings and
1,158 original observations with 1,165 source records. Discovery
validates the pinned projections. Qin et al.'s unversioned Y call
stays outside the registry's YFull 12.03 mapping. A separate comparison
view uses the reported PF6250 change at hg19 position 8,439,542 to
anchor R1b on Yleaf YFull 14. The reported M781 change does not agree
with the reference entry at 21,917,832. We leave it unresolved. The
two mitochondrial names map directly onto PhyloTree RSRS 17.2.

Discovery's lineage comparator tests literal and branch agreement in
each system. In [the results](outputs/comparisons.tsv), ancestor and
descendant describe the query label relative to the target label.
They say nothing about which person lived earlier. Unresolved rows
can include separate descendants with a shared higher node. Flags
and missing calls remain unresolved. The 1,921 rows comprise two
sets of 763 maternal observations and 395 paternal records. The
[controls](outputs/controls.tsv) test detection of known lineages.
They cannot estimate the fraction of compatible labels that represent
recent relatives.

## Reading the published statistics

[Table S13](outputs/contrasts.tsv) uses the ordering
`f4(Fudamen, Chaocheng group, reference, Mbuti)`. Join on the reference
name across the three differently ordered blocks. The sheet labels
the third block S14C while the article refers to it as S13C.
The other 24 people have 240 reported comparisons, the pair 201
and the transversion block 12. All 12 repeat the same five numeric
fields from the pair's main comparisons. A blank in one block means
that the sheet lacks that comparison.

[The model table](outputs/models.tsv) retains the printed column
headings with their original column letters. In S14B the two columns
headed as proportions do not sum to one in the Chaocheng rows.
Columns E and F do, even though F is headed as a standard error.
We use only the source identities and cite the article for the
approximate mixture estimate. We did not fit a model, recompute
allele-sharing statistics or measure shared genomic segments.
