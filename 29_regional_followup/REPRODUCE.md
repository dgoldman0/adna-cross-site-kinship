# Reproducing Study 29

Use the public AADR v66.p1 archive (doi:10.7910/DVN/FFIDCW), the
five-panel release in [inputs](outputs/inputs.tsv) and Genetic Network
Discovery 9d142de. [Sources](outputs/sources.tsv) records the toolkit,
analysis code and study input hashes. The standalone verifier uses only
the standard library. The numerical scripts also require the toolkit
dependencies, GCC, a C++ compiler, zstd and a system supporting fork.
Run from the repository root. `REGISTRY` contains the archived releases,
`TOOLKIT` is the checkout and `AADR` holds the four public files.

```sh
set -e
export PYTHONPATH="$TOOLKIT" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
study=29_regional_followup
python3 -B "$study/test_directions.py"
python3 -BS "$study/verify.py" --toolkit "$TOOLKIT"
python3 -B "$study/prepare_rosters.py" --archive "$AADR" --registry "$REGISTRY" --builder "$TOOLKIT"
scratch=$(mktemp -d)
for group in old later
do
    nice -n 15 python3 -B "$study/review.py" --group "$group" --archive "$AADR" --workers 4 --out "$scratch/$group"
    for file in "$scratch/$group/"*.tsv
    do
        cmp "$file" "$study/outputs/$group/${file##*/}" || exit 1
    done
done
nice -n 15 python3 -B "$study/triangles.py" --archive "$AADR" --out "$scratch/starts.tsv"
cmp "$scratch/starts.tsv" "$study/outputs/starts.tsv"
python3 -BS "$study/verify.py" --toolkit "$TOOLKIT"
```

The final numerical runs took 143 seconds for the earlier panels,
88 seconds for the later panels and 19 seconds for the two triangles.
The repeated fits matched the earlier tables byte for byte except
for the added priority checks. Existing stability rows also matched.
The initial tables remain at 37ac47d. The `--summarize` option on
`verify.py` rebuilds derived summaries and the source manifest.

## Reading the tables

Each panel has [counts](outputs/old/counts.tsv) for its main fit.
The Dulan main fit uses highland references and reports focal pairs only.
The pair tables retain flags, nominations, controls and prior links.
Three prior identity holds were applied in the original five panels.
A usable value in the new chromosome audit cannot clear a prior hold.

`common_cm` is the longest four-way intersection in a single fit.
`common_window` is the first full interval receiving majority support
from each end. The two strongest individual windows can fall elsewhere.
An absent window or vote count indicates insufficient evidence under
that test. The two orders share the same data and seeds.

The degree tables code unrelated as 0 and the six pair models as 1–6.
An omitted chromosome of 0 uses the full map. The summary gives the
best model, those within two log units, the peak log likelihood ratio
and the number of omissions retaining the same best set. The two
`both` columns count substitution classes with excess matches of
both alleles in the genome or longest common interval, out of six.
`previous_measure` records selected earlier measurements using each
study's original definition. A dash indicates no lookup result.
The earlier secondary evidence is not an exhaustive literature audit.

The [starts table](outputs/starts.tsv) gives inclusive ranges of qualifying
window starts at 0.01 cM spacing. Adjacent windows overlap extensively.
The number of qualifying starts is a coordinate count, never a number
of independent genetic observations.
