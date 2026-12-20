# Reproducing the Lake Sevan comparison

The [design](DESIGN.md) was committed at `21eaa4c` before genotype scoring. The [input manifest](outputs/inputs.tsv) identifies the four public archive files, the original Southern Arc supplement and the three members examined. The [computation manifest](outputs/provenance.tsv) records SHA-256 digests of the research dependencies, discovery modules, input tables and all eleven compute-host result tables. Paths are relative to the research or discovery repository as indicated by the first column.

## Offline audit

Run from this directory with Python 3.11 or later. The first command uses only the standard library and this research repository.

```sh
python3 -B verify.py
```

The verifier checks the frozen measurements against their digests, reconstructs chromosome identity decisions, applies both marker thresholds, checks the common windows against all saved draws, sums the chromosome contributions and repeats the 44 omissions. It checks the portable links against the original intervals and rebuilds the summaries and the [figure](figures/families.svg). These checks do not repeat genotype inference.

For the network replay set `BUILDER` to the root of [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery) at `567f3118ce204f70df4c00556b4bc9682e424652`. The following commands rebuild the network in a temporary directory, then run the existing command-line searches on the published panel. Use a fresh directory for each search.

```sh
set -eu
mkdir -p work
run=$(mktemp -d work/review.XXXXXX)
python3 -B verify.py --builder "$BUILDER"
PYTHONPATH="$BUILDER" python3 -B -m genetic_network.pedigrees outputs/panel.jsonl \
  --evidence outputs/evidence.jsonl --via '*' --out "$run/via"
cmp outputs/suggestions.tsv "$run/via/candidates.tsv"
PYTHONPATH="$BUILDER" python3 -B -m genetic_network.pedigrees outputs/panel.jsonl \
  --evidence outputs/evidence.jsonl --chains --max-intermediaries 2 --out "$run/chains"
```

Both searches returned the same comparison through one intermediary. The five starting people are the members of the two published mother–son families, including the other man in Noratus Tomb 4. The family evidence file holds the birth ranges and both parental directions. The panel carries measured intervals only for recorded pairs. A link's reference gives the two master identifiers, marker set and segment number in [segments.tsv](outputs/segments.tsv). Subtract the [chromosome offset](outputs/map.tsv) from each panel coordinate to recover the original cM value.

## Rebuild the source tables

Use [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) and the [Southern Arc authors' supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip). Set `ARCHIVE` to the directory with the four files in the manifest and `SUPPLEMENT` to the downloaded ZIP. The two metadata paths can also be supplied separately. The published samples derive from [Lazaridis et al.](https://doi.org/10.1126/science.abm4247), [Allentoft et al.](https://doi.org/10.1038/nature14507) and [Damgaard et al.](https://doi.org/10.1038/s41586-018-0094-2). Their public accessions are in [people.tsv](outputs/people.tsv).

```sh
python3 -B verify.py --builder "$BUILDER" --supplement "$SUPPLEMENT" \
  --anno "$ARCHIVE/v66.p1_1240K.aadr.PUB.anno" \
  --ind "$ARCHIVE/v66.p1_2M_compatibility.aadr.patch.PUB.ind"
```

This regenerates the 52 people, [14 exclusions](outputs/excluded.tsv), publication crosswalk, seven [relationships](outputs/relationships.tsv) and input manifest and compares the files byte for byte. The specimen review used Data S1, Data S2 and Supplementary Materials pages 77–80. The spreadsheet crosswalk covers the 47 people with newly reported data in that publication. The other five have the archive identifiers and source references. The field `other_ids` lists everyone else named in a source cell, including aliases and people outside the sample. Only the explicit pair descriptions checked in `cohort.py` supply relationship controls. The coordinate review flags deviations greater than 1 km between sources. The date-change field compares the complete date strings.

## Repeat the measurements

Use a Linux compute host with the public files read-only, Python, NumPy, SciPy, GCC, G++ and zstd. The initial run used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1 and G++ 15.2. The study reuses the research modules from `3dc0ab03b7e1bd4754404dee7cae8538eb7dd07a` and the discovery revision above. The roster comes from the checked-in metadata review. The compute script checks the four hashes and reconstructs assay order before it reads genotypes. It streams only selected rows into a temporary matrix.

```sh
set -eu
mkdir -p work
run=$(mktemp -d work/measurement.XXXXXX)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python3 -B measure.py \
  --archive "$ARCHIVE" --builder "$BUILDER" --workers 6 --out "$run/results"
for file in "$run"/results/*.tsv
do
  cmp "$file" "outputs/$(basename "$file")"
done
python3 -B build.py --builder "$BUILDER" --out "$run/review"
for file in "$run"/review/*
do
  cmp "$file" "outputs/$(basename "$file")"
done
```

The six-worker measurement took 18.6 seconds on GEEKOM. A three-worker replay took 25.0 seconds and reproduced all eleven tables byte for byte. These times include input checks and extraction and exclude source retrieval, review and transfers. Numerical library changes may affect rounding. Investigate any digest difference before using a regenerated result.

## Reading the tables

| Tables | Interpretation |
|---|---|
| [Setup](outputs/setup.tsv), [rotations](outputs/fit.tsv), [screen](outputs/screen.tsv) | Adaptive panel, held-out predictions, marker overlap, regional scores and segment dispositions for each unordered pair |
| [Chromosome counts](outputs/mismatch.tsv), [identity](outputs/identity.tsv) | Mismatches divided by jointly observed sites on each autosome before adaptive filtering, followed by the minimum and maximum relative to chromosome-specific medians |
| [Draws](outputs/draws.tsv), [cases](outputs/cases.tsv) | Priority and density selections for qualifying intervals, then recorded pairs, leads and the direct Tomb 4 comparison |
| [Pair ledger](outputs/pairs.tsv), [summary](outputs/summary.tsv) | Date gaps, review flags, geographical categories, genome-wide decisions and the reproducible subset |
| [Interval measures](outputs/measures.tsv), [segments](outputs/segments.tsv) | Separate eight-pair network scan. The labels all, ts and tv denote all markers, transitions and transversions. Frequency counts exclude the tested family |
| [Models](outputs/models.tsv), [scores](outputs/scores.tsv), [chromosome terms](outputs/chromosomes.tsv), [comparisons](outputs/comparisons.tsv) | A is the mother, B her son and C the man buried with her. Each transmission runs from parent to child. Other letters represent unobserved people. Zero degree denotes no modeled recent connection. Omission zero uses all chromosomes. The best competing group can include a descendant through the son |
