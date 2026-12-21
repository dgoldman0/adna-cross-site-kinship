# Checking the Noratus chronology

The [study design](DESIGN.md), recorded in `cf0312e`, fixes the panel,
controls, model comparisons and age scenarios. The previous results at
`2a6ac06897c43f6bf35ad1b6fc2115314da26fa9` were known. They included
the pair screen, interval measurements, archive relationships and
differences between publication and archive dates. The separate tests
using possible skeletal ages, the calendar projections for related
parents and the age represented by petrous bone are exploratory extensions.
They leave the genetic scores unchanged.

The chronology study moved from the Armenian regional directory to
Study 24 after `f219556`. The regional panel, source material and pair
measurements remain in [Study 14](../14_south_caucasus/armenia/README.md).
The [review of validation evidence](STANDARDS.md) draws on those
measurements and the subsequent [three-person tests](subnetwork/REPRODUCE.md).
The latter have a separate design, measurement tables and verifier.
The [merged search](merged/REPRODUCE.md) checks the wider graph and
the direct comparisons against people outside the Armenian panel.

## Source trail

The [input manifest](outputs/inputs.tsv) identifies the three versions of
the [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW),
the [Southern Arc supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip)
and the [sample](https://cdn.elifesciences.org/articles/79714/elife-79714-supp2-v1.zip)
and [radiocarbon](https://cdn.elifesciences.org/articles/79714/elife-79714-supp3-v1.zip)
files of Antonio et al. We matched the 39 people by master identifier
across releases, checked sex and compared specimen codes. Twenty Noratus
records have Southern Arc sample and library rows. The additional Noratus
individual RISE412 is from another study. Of the 21 archive entries from
Noratus and 18 from Beniamin, 19 and four entered the regional panel.
The earlier [roster](../14_south_caucasus/armenia/outputs/people.tsv) and [exclusions](../14_south_caucasus/armenia/outputs/excluded.tsv)
govern selection. No DNA from outside that study entered these comparisons.

The [release history](outputs/versions.tsv) labels the three metadata files
54, 62 and 66. Version 62 lacks the family field used in the other two
versions. In version 66 the two adjacent fields for summed runs of
homozygosity carry the same heading. The table takes the first and
cross-checks the separately labelled field for runs over 20 centimorgans
in version 62. For I18467 these releases give 148.57 and 148.28 centimorgans,
respectively. These values describe one person's genome. They are
distinct from the lengths estimated between two people.

Two published sources inform the interpretation of the tomb numbers.

* [Nora Yengibaryan, 2019, pp. 1–2](https://tert.nla.am/archive/NLA%20AMSAGIR/Aramazd/2019%281%29_ocr.pdf#page=5)
  identifies the third Noratus cemetery by location, excavation leaders
  and sample of 26 tombs, and describes the upper burials in Tombs 18
  and 21. Compare the Southern Arc supplementary text, pp. 78–79. The
  accessible text gives no layer assignment for P5778 or P5781. We
  could read the library's indexed text but could not retrieve the full
  journal file for a local checksum. The earlier excavation summary
  cited there (Piliposyan, 1991, pp. 29–31) remains unchecked.
* [Anahit Yu. Khudaverdyan, 2018, Table 3](https://doi.org/10.46469/mq.2018.59.1.2)
  lists Noratus burial numbers and age estimates. We read the
  [author's text](https://www.academia.edu/37289682/Tumpline_Deformation_on_Skulls_from_Late_Bronze_and_Early_Iron_Age_Armenia_A_Cause_of_Enigmatic_Cranial_Superstructures_The_Mankind_Quarterly_2018_Vol_59_1_P_8_30).
  The three manually transcribed age intervals in `limits.conditional`
  are hypothetical inputs only. They are not keyed to the genetic
  accession numbers. No age was assigned from sex alone.

## Offline checks and fresh source extracts

Use this directory in a complete checkout. Python 3.13 was used. The first
command uses the standard library. It verifies paired replay hashes, studies
the chromosome contributions and rebuilds the derived tables and figure.
It checks the calendar solver against exhaustive enumeration for a small
integer example and independently calculated extrema for every simple
history. It cannot reconstruct new likelihoods without genotype calls.

```sh
python3 -B verify.py
```

Set `ARCHIVE` to the directory of the four public v66.p1 files and
`BUILDER` to [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/9918977b19a82bdccd97ec60a1e3246dcb81660a)
at `9918977b19a82bdccd97ec60a1e3246dcb81660a`. The source check uses
the original study's [supplement files](../14_south_caucasus/armenia/REPRODUCE.md)
in `../14_south_caucasus/lake_sevan/work/arc.zip` and
`../14_south_caucasus/armenia/work/` (both `supp2.zip` and `supp3.zip`).
Use `--arc` and `--folder` to supply other locations. The earlier data
files below contain only annotations. The manifest pins their SHA-256
hashes. Both downloaded files matched the Dataverse MD5 checksums.

```sh
set -eu
mkdir -p work
run=$(mktemp -d work/test.XXXXXX)
for id in 7052552 13994492
do
  curl -fsSL "https://dataverse.harvard.edu/api/access/datafile/$id" -o "$run/$id"
done
python3 -B verify.py --archive "$ARCHIVE" --old "$run" --builder "$BUILDER"
```

## Recheck the reference families and sequence inventory

The offline verifier reconstructs [the recorded pairs](outputs/reference_pairs.tsv)
from the [family records](../14_south_caucasus/armenia/outputs/relationships.tsv),
[original review](../14_south_caucasus/armenia/outputs/review.tsv) and
[primary comparisons](../14_south_caucasus/armenia/outputs/measurements/main.tsv).
The deficit is 100 times one minus the ratio of observed to expected
differences. Rank one is the smallest ratio among the 7,258 scored pairs,
before the allele symmetry check. Two pairs lacked sufficient overlap.
The six lower-coverage comparisons come from a separate fit and receive
no rank. The [calendar diagnostic](outputs/date_assignments.tsv) uses
published dates only. Positive numbers give gaps in years, negative
numbers give the length of overlap, and zero means the ranges touch.
The four dates come from the Beniamin panel, a subset of the 12 directly
dated people at that site. Only the row marked `published` represents
the laboratory assignments used in the study.

The [ten alignment records](runs.tsv) combine Southern Arc Data S1
(columns S and T), Antonio et al. supplementary file 2, the [Beniamin
run selection](../14_south_caucasus/armenia/outputs/alignments.tsv)
and the European Nucleotide Archive report for PRJEB54831.
For capture data, match the sample alias and the nuclear library ending
in `.1240K`. For shotgun data, match the alias and mapped experiment.
Use only the submitted BAM, excluding its index. The two columns for
site counts retain publication and archive values separately. Coverage
refers to the published mean depth on capture targets or across the
shotgun genome, respectively.

The offline check verifies the SHA-256 digest of the selected records.
The following optional check rebuilds that selection from the source
tables and the public metadata report. It reads no alignments. File
sizes and MD5 values are those provided by the archive. They have yet
to be checked against downloaded sequence files for this study.

```sh
curl -fsSL 'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB54831&result=read_run&fields=run_accession,sample_accession,sample_alias,experiment_alias,library_name,submitted_ftp,submitted_md5,submitted_bytes,fastq_bytes&format=tsv&limit=0' -o "$run/ena.tsv"
python3 -B verify.py --runs "$run/ena.tsv"
```

## Genetic replay

Use the same shell variables and a fresh output directory. The runs used
NumPy 2.5.5, GNU C++ 15.2, Zstandard 1.5.7 and the pinned toolkit.
The six-worker run took 17.5 seconds, the reverse four-worker run 18.6
seconds. Both runs re-extracted the panel and reproduced all 7,875
identity dispositions and chromosome medians before fitting. The four
measurement files matched byte for byte.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B score_dates.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --out "$run/main" --workers 6
nice -n 15 python3 -B score_dates.py --archive "$ARCHIVE" --builder "$BUILDER" \
  --out "$run/reverse" --workers 4 --reverse
python3 -B sources.py --archive "$ARCHIVE" --old "$run" --out "$run/results"
python3 -B assessment.py --primary "$run/main" --reverse "$run/reverse" --out "$run/results"
diff -qr outputs "$run/results"
```

[The toolkit](outputs/kinship_code.tsv) follows transmitted chromosome
copies through each [family tree](outputs/models.tsv). We pass the first
person in columns `a` and `b` as A and the second as C. B is unobserved.
The observation model sums over the missing copy. Each position contributes
one allele per person. The calculation integrates reference frequency
uncertainty and assumes an error probability of 0.005. The [maps](outputs/maps.tsv)
give the number of family representatives and selected markers. The
independently spaced transversions overlap the all-marker data. We report
the fits separately.

* `line2` means A is a grandparent of C and `reverse2` reverses the order.
  For `full1_2`, A is one generation and C two generations from their
  common ancestral couple. The two siblings in that history share both
  parents. In `half1_1`, A and C have just one parent in common.
  Opposite orientations have equal genetic scores on this map.
* [Scores](outputs/likelihoods.tsv) use natural log likelihoods relative
  to no recent link. The [degree comparison](outputs/ranks.tsv) takes
  the maximum score within each degree. The margin is the difference
  between the two highest degree scores. It has no probability calibration.
  Degree zero denotes the background model. Comparisons across families
  vary in coverage and marker choice. The [chromosome sums](outputs/chromosomes.tsv)
  reproduce the full fits within 0.000002 log units.
* For dates, each parent must be alive when the next person is born.
  Each bound on a difference of two years gives a directed inequality.
  [The calendar solver](limits.py) finds tight bounds by summing constraints
  along shortest paths. A negative cycle rules out the assignment.
  BCE years are negative. The signed maximum separation in a given
  direction can itself be negative if the opposite order is compulsory.
  The [pair table](outputs/calendar.tsv) reports the minimum shift in the
  Noratus range required for any solution with the Beniamin range held
  fixed. The [three-person table](outputs/three_people.tsv) imposes a
  second relationship to the published relative at Noratus. Its
  `all_dates` column uses all three dates. Its `feasible` and range
  columns omit the focal Noratus date. Extrema across distinct feasible
  graphs are outer limits, without weights or a claim about all
  intervening years.
* The [petrous bone calculation](outputs/petrous_dates.tsv) adds a time
  for the carbon measured at Beniamin. The radiocarbon range constrains
  that time. Person C must have been alive then. In `during_life` the
  time can fall anywhere from birth through death. In `early` it must
  also fall within five years of birth. The `carbon_age` fields give C's
  age at that time in years. The two `noratus` columns bound A's death
  when the archaeological interval is omitted. The calculation represents
  the carbon with one effective date, without modelling collagen mixtures,
  dietary offsets or the radiocarbon probability distribution. See the
  [discussion and sources](README.md#what-if-the-radiocarbon-date-reflects-childhood).

The reuse of the same data, simple pedigrees, sex-averaged map and
assumed limits on age preclude using these estimates as independent
radiocarbon dates or proof of a particular pedigree.
