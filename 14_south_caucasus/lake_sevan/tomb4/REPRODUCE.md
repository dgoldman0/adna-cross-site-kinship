# Reproducing the Tomb 4 comparison

## Inspect the saved measurements

The [design](DESIGN.md) was registered at `fe9a3d5`. Run these commands from the Tomb 4 study directory. The first uses Python 3.11 or later and the files in this repository. For the remaining commands set `BUILDER` to the root of [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery) at `567f3118ce204f70df4c00556b4bc9682e424652`. The small numerical tests also require NumPy.

```sh
python3 -B verify.py
python3 -B verify.py --builder "$BUILDER"
OPENBLAS_NUM_THREADS=1 python3 -B selftest.py "$BUILDER"
```

The offline verifier checks the [computation manifest](outputs/provenance.tsv), the identity comparisons, interval totals, control selection and compatibility decisions. It sums the 22 chromosome contributions, repeats the ranking after omitting each chromosome and rebuilds the summary tables and figure. With the builder it also checks the external code and repeats the date calculations. The numerical tests compare parental genotype integration with explicit allele enumeration, expected sharing with the transmission states and projected birth constraints with direct feasible assignments. Recounting reads and simulating pedigrees require the original public files.

## Rebuild from public data

1. Follow the [Lake Sevan source review](../REPRODUCE.md#rebuild-the-source-tables). The registered cohort, family representatives, date strings, public supplement and publication crosswalk come from that study. Set `ARCHIVE` to the directory containing the four public [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) files.
2. Set `ALIGNMENTS` to a directory containing the three nuclear alignments from the [Southern Arc study](https://doi.org/10.1126/science.abm4247). The [run selection](runs.tsv) gives sample and run accessions, library names, URLs, byte counts and archive MD5 values. To repeat the selection use the [European Nucleotide Archive file report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB54831&result=read_run&fields=run_accession,sample_accession,sample_alias,experiment_alias,library_name,submitted_ftp,submitted_md5,submitted_bytes,fastq_bytes&format=tsv) for PRJEB54831. Match the sample alias to the master identifier and the library name to that identifier followed by `.1240K`. The submitted BAM is the first file for each selected run. Omit the mitochondrial runs. Indexes are rebuilt in the working directory. Compare the inputs against [the SHA-256 manifest](outputs/inputs.tsv).
3. Use Linux, Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1, pysam 0.24.1, G++ 15.2 and zstd for the original numerical environment. Changes to random number generation, rounding or simulated crossover sampling can affect exact replay. Use a fresh output directory. Intermediate genotype arrays and links to the alignment files remain in its `work` subdirectory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
run=$(mktemp -d work/replicate.XXXXXXXX)
dest=$run/results
nice -n 15 python3 -B preprocess.py --archive "$ARCHIVE" --alignments "$ALIGNMENTS" \
  --workers 3 --out "$dest"
nice -n 15 python3 -B assess.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --workers 6 --out "$dest"
python3 -B provenance.py --builder "$BUILDER" --out "$dest"
python3 -B summary.py --src "$dest" --out "$dest"
python3 -B verify.py --builder "$BUILDER" --folder "$dest"
for file in outputs/*.tsv
do
  cmp "$file" "$dest/$(basename "$file")"
done
```

## Transfer and replay checks

The three public alignments totaled 2,698,221,749 bytes and took 15 minutes 35 seconds to retrieve. The first transfer of I18483 failed the archive checksum. A compressed block failed its internal integrity check at zero-based offset 124,020,334. A fresh request for bytes 124,020,334–124,034,656 inclusive from the same archive replaced that block in a separate copy. The corrected file and both other files matched the archive sizes and MD5 digests. The SHA-256 digests in the manifest identify the verified files used for analysis.

Preprocessing on GEEKOM took 39.5 seconds with three workers, followed by 25.1 seconds for the pedigree checks with six workers. A second run with two and four workers took 41.1 and 32.7 seconds respectively and reproduced all 21 tables byte for byte. These timings exclude transfers. The overview graphic can be regenerated from the checked-in fits with `python3 -B pair_figure.py`.

## Reading the tables

A denotes the mother I18483, B her son I18276 and C the man from her tomb I19326. The original [hypothesis table](../outputs/models.tsv) gives the directions of each transmission and the expected degree for every pair. BC is the focal pair. A first-allele count uses the first allele in the marker file, coded as two in the packed archive. A missing person contributes a constant read likelihood at that marker.

| Files | Contents |
|---|---|
| [Quality](outputs/quality.tsv), [recounts](outputs/recounts.tsv), [identity](outputs/identity.tsv) | Counts per capture, five independently recounted 250 kb windows per person and concordance against every archive assay. Third-allele and high-depth exclusions can overlap. |
| [Scans](outputs/scans.tsv), [segments](outputs/segments.tsv) | Pair, marker selection, half-open map intervals in centimorgans and intersections with the original chromosome 5 interval. The `single` scan uses the original single-allele calls. |
| [Local comparisons](outputs/local.tsv), [profiles](outputs/banks.tsv), [transmission](outputs/transmission.tsv) | The 49 other people supply 1,169 background pairs, five controls and two comparisons held apart in Tomb 1. Each simulated observation profile uses the measured marker map. |
| [Pair fits](outputs/fits.tsv), [summary](outputs/compatibility.tsv), [confusion](outputs/confusion.tsv) | Tail fractions for 31 relationships under seven conditions. The confusion table counts how often the tested model accepted pairs simulated under the generating model. |
| [Controls at focal coverage](outputs/controls.tsv), [at their own coverage](outputs/matched.tsv) | The second calculation repeats the recorded classes with each pair's original marker positions. Both use single-allele calls. |
| [Single-allele reductions](outputs/reductions.tsv), [pair reductions](outputs/pair_reductions.tsv) | Scores after restriction to the original observations and maximum site differences from the two-person calculation when one shared copy is certain. |
| [Joint fits](outputs/joint.tsv), [chromosomes](outputs/chromosomes.tsv), [contrasts](outputs/contrasts.tsv) | Natural log likelihoods relative to three unrelated founders. Positive gaps favor the named group over the best outside it. The last two columns subtract a half-brother or grandfather score from the uncle score. Omission zero uses all chromosomes. |
| [Date scenarios](outputs/calendar.tsv) | Counts of assignments to observed people under each set of burial years and ages. For histories containing the known mother and son the denominator conditions on their feasible age difference. |

## How the checks relate

The [two-person model](../../../02_pacific/adaptive/PEDIGREE.md#how-to-reproduce-the-analysis) classifies simulated pairs by the amount and distribution of shared DNA. In the result tables `direct_d` spans d generations, `full_d` represents a shared ancestral couple and `half_d` a shared ancestor, with d the degree. `double_a_b` combines two full collateral relationships on opposite sides. Each tail calculation uses the distance to the 64th nearest of 4,096 reference simulations, with a further 4,096 for calibration. The seven conditions cover the primary read scan, removal of additional local sharing, lower simulated error, transversions, starting penalties of 8 and 12 instead of 10, and the single-allele comparison. The additional sparse scan tests spacing alone.

For the three-person comparison, [the observation calculation](diploid.py) enumerates which of the six observed chromosome copies descend from the same founder copy at each transmission state. It sums the products of the three genotype likelihoods over all allele assignments to distinct copies. A beta distribution with a half-count added to each local allele count integrates uncertainty in the frequency once per position. The [original forward algorithm](../../../03_adaptive_kinship/joint/forward.cpp) then sums over transmissions along each chromosome. Every model uses the same positions within a setting. The transversion analysis restricts that map. The pair scan selects its own transversions before spacing. Marker counts therefore differ between the two procedures.

The [date calculation](dates.py) projects the generation limits onto the three observed birth years by taking all shortest paths through the birth inequalities. For each mother and son birth assignment, a cumulative sum counts the other man's allowed years. Each possible burial year and age at death has equal weight within a scenario. Unknown ancestors need only a feasible birth assignment. The result is sensitive to the age limits and to the assumption that burial dates vary independently.
