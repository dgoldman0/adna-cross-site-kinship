# Reproducing the Armenian comparison

Run these commands in this directory. The [design](DESIGN.md) was recorded
at `ff0bb9e` and the roster, specimen checks and comparison plan at
`f821640` before genotype scoring. The [dependencies](outputs/dependencies.tsv)
identify the prior studies and the version of the network toolkit used here.

## Offline checks

```sh
python3 -B verify.py
```

This uses the standard library and the study repository. It checks the
stored [measurement hashes](outputs/replay.tsv), all identity dispositions,
the panel definitions and both sets of marker selections. It independently
counts the 12-centimorgan windows, checks segment lengths against the
totals, tallies the saved Y observations and reconstructs the review tables,
calendar figure, panel and evidence. It also checks the retained original
profiles, links, starting roles, evidence and Tomb 4 suggestion. An offline
audit cannot reconstruct genotype measurements from the summaries.

Set `BUILDER` to [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery)
at `9918977b19a82bdccd97ec60a1e3246dcb81660a` for a full network replay.
The second search allows up to two intermediaries. Both searches returned
the one known path through the Lchashen son.

```sh
set -eu
mkdir -p work
run=$(mktemp -d work/replay.XXXXXX)
python3 -B verify.py --builder "$BUILDER"
PYTHONPATH="$BUILDER" python3 -B -m genetic_network.pedigrees outputs/panel.jsonl \
  --evidence outputs/evidence.jsonl --via '*' --out "$run/via"
cmp "$run/via/candidates.tsv" ../lake_sevan/outputs/suggestions.tsv
PYTHONPATH="$BUILDER" python3 -B -m genetic_network.pedigrees outputs/panel.jsonl \
  --evidence outputs/evidence.jsonl --chains --max-intermediaries 2 --out "$run/chains"
```

The panel has 74 starting people, five inherited and 69 new. Each of
the 121 profiles was also queried explicitly to produce the [reach
table](outputs/reach.tsv). A complete group in the undirected graph can
exceed the set reachable along overlapping intervals. The [original
segment table](outputs/segments.tsv) retains the references used by the
52-person panel. New links refer to [the wider measurements](outputs/measurements/segments.tsv).
Both sets apply the same [map offsets](outputs/measurements/map.tsv)
to chromosomes 8, 17 and 21. The family records use possible birth
ranges from 100 years before the earliest burial date through the latest
burial date. Two date holds prevent active links or nominations through
the disputed Beniamin relationships.

## Public records

Set `ARCHIVE` to the directory containing the four public [Allen Ancient
DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) files named in
[inputs.tsv](outputs/inputs.tsv). Roster reconstruction uses the annotation
and individual index. Genome-wide scoring checks all four files including
the compressed matrix. No genotype files are distributed with this study.

Download the Southern Arc [supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip)
to `../lake_sevan/work/arc.zip` and the [Ghalichi workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11602729.1/41586_2024_8113_MOESM4_ESM.xlsx)
to `../../20_middle_east/work/41586_2024_8113_MOESM4_ESM.xlsx`. Existing
copies can be supplied with `--arc` and `--ler`. Put the two [Antonio
et al.](https://doi.org/10.7554/eLife.79714) supplements and the European
Nucleotide Archive run report into `work` or provide `--folder`. This
example uses a fresh folder and the same shell variables as above.

```sh
mkdir "$run/sources"
for n in 2 3
do
  curl -fsSL "https://cdn.elifesciences.org/articles/79714/elife-79714-supp${n}-v1.zip" \
    -o "$run/sources/supp$n.zip"
done
curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB53564&result=read_run&fields=run_accession,sample_accession,sample_alias,experiment_alias,submitted_ftp,submitted_bytes,submitted_md5&format=tsv&limit=0' \
  -o "$run/sources/ena.tsv"
python3 -B verify.py --archive "$ARCHIVE" --builder "$BUILDER" --folder "$run/sources"
```

This comparison reproduced all ten prepared tables. The [alignment
records](outputs/alignments.tsv) retain the four relevant mapped runs
from the report. Changes elsewhere in that live report have no bearing on
this comparison.

* Southern Arc Data S1 and S2 cover 110 people including the lower-coverage
  group. [Family citations](outputs/relationships.tsv) give the rows
  containing the family description separately from each person's row.
  Rows 134 and 143 describe the two brothers' families at Bagheri-Tchala,
  also called Bakheri Chala. The family record remains useful even though
  one member, I14603, fails archive quality requirements. Brardzryal is
  called Bragdzor in the publication.
* Supplementary files 2 and 3 give specimen details and calibrated dates
  for the four Beniamin individuals. The code verifies the laboratory
  number, radiocarbon age and uncertainty. It also checks the exclusion
  of R11655 in file 2, row 85. Published limits retain the precision of
  the tables. We did not recalibrate the radiocarbon measurements.
* The [Lernakert checks](outputs/lernakert.tsv) cover five participants.
  Two methods in the [source study](https://doi.org/10.1038/s41586-024-08113-5)
  each list all ten pairs as unrelated. The remaining seven Armenian
  individuals use archive intervals in both calendars.
* The [source table](outputs/dates.tsv) keeps the original multi-code
  assignments for I11855, I18478 and I19340. The last refers twice to
  burial 513. I11855 carries two skeleton numbers and I18478 two burial
  codes. Each contributes one profile. No new link uses either disputed
  assignment. Apart from I18470, only I20436 has disjoint source and
  archive dates. The latter now has a direct date at Sarukhan of
  1199–989 BCE. We use the archive for eligibility throughout.

The first roster parser recognized `Direct:` followed by a calibration
method but missed the standalone value `Direct` for I19328 and I20439.
The correction matches the original Lake Sevan classifications. It changed
the direct-date flags for 91 pairs, restoring 199 overlapping direct
comparisons between the groups from 183. No individual, burial range,
comparison, marker or threshold changed. An eight-worker replay with the
corrected roster reproduced every original measurement byte for byte.

## Repeating the measurements

The runs used Python 3.13.18, NumPy 2.5.5, pysam 0.24.1, the GNU
compiler suite 15.2 and Zstandard 1.5.7. Keep a full checkout with its
prior studies. Use fresh destinations. The scripts read the checked-in
roster and public run references. The first two runs took 47 and 59
seconds sequentially. The additional date check took 54 seconds.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B measurements.py --archive "$ARCHIVE" --workers 10 --out "$run/main"
nice -n 15 python3 -B measurements.py --archive "$ARCHIVE" --workers 7 --reverse --out "$run/reverse"
nice -n 15 python3 -B y_reads.py --data "$run/reads" --fetch --out "$run/y1"
nice -n 15 python3 -B y_reads.py --data "$run/reads" --reverse --out "$run/y2"
python3 -B armenia.py --archive "$ARCHIVE" --builder "$BUILDER" --folder "$run/sources" --out "$run/result"
python3 -B results.py --primary "$run/main" --replay "$run/reverse" \
  --y1 "$run/y1" --y2 "$run/y2" --out "$run/result"
python3 -B build.py --builder "$BUILDER" --src "$run/result" --out "$run/result"
diff -qr outputs "$run/result"
```

The [identity check](outputs/measurements/identity.tsv) requires all 22
autosomes and compares mismatch rates with the median for people in
different recorded families. All 7,875 comparisons cleared it. The
[regional model](../../03_adaptive_kinship/METHOD.md) retained a single
group in each rotation. In the [main fit](outputs/measurements/main_fit.tsv)
554,769 markers passed the filters, including 109,987 transversions. The
[reference for the second segment model](outputs/people.tsv) has 107
people before omitting the tested families. That model was applied to
66 selected comparisons using all markers, transitions alone and
transversions alone. Its lengths are sensitive to marker density. The
two models use the same underlying observations.

The [Y reads](outputs/measurements/y_profiles.tsv) come from the three
male Beniamin samples. The script verifies each full index against the
deposited MD5, checks the header and reads 11,167,333 bytes in indexed
ranges, plus headers and indexes. [Hashes of the retrieved ranges](outputs/measurements/y_inputs.tsv)
cover only the bytes named there. Counting the 211,690 Y alignment
records twice, in opposite sample orders, produced the same [four
observations before filtering](outputs/measurements/y_fragments.tsv)
and [twelve marker results](outputs/measurements/y_calls.tsv). One
observation failed the end-distance filter. The Y comparison uses the
GRCh37 positions, allele directions and masking flags from the [Levant
and Lake Sevan comparison](../../23_levant_sevan/hazor/outputs/substitutions.tsv).
Neither these markers nor the associated catalogue labels create autosomal
links.
