# Reproducing the Västerhus validation

From this study directory, run `python3 -B verify.py` for an offline check
with the standard library. It compares local Study 1 inputs to the recorded
digests, checks the read summaries and reconstructed family counts, and
recalculates scores, direction tests and selected-window ranks from compact
tables. The [checksums](checksums.sha256) cover all 17 tables. Recreating
the calls from the public archive is a separate operation.

## Inputs

The [manifest](outputs/inputs.tsv) distinguishes direct file hashes, the
[upstream sources recorded in Study 1](../01_viking_age_pilot/outputs/inputs.tsv)
and digests of arrays derived here. The latter cover array bytes in C order
and record the data type. The upstream records include the original AADR
v66.p1 archive, marker and individual metadata, annotations and the genome
coordinate conversion chain. This study reads the selected Viking array
and public marker file. It does not re-extract the whole archive.

| Person | Role | Public sequencing run |
|---|---|---|
| mbv111 | Mother | [ERR16680370](https://www.ebi.ac.uk/ena/browser/view/ERR16680370) |
| mbv190 | Father | [ERR16680394](https://www.ebi.ac.uk/ena/browser/view/ERR16680394) |
| wes056 | Daughter | [ERR10643317](https://www.ebi.ac.uk/ena/browser/view/ERR10643317) |
| mbv250 | Son | [ERR16680404](https://www.ebi.ac.uk/ena/browser/view/ERR16680404) |
| VK20 | Historical comparison | [ERR4059487](https://www.ebi.ac.uk/ena/browser/view/ERR4059487) |

The [published pedigree](https://doi.org/10.1126/sciadv.aeb8588) and
[Study 1's family analysis](../01_viking_age_pilot/stage3_kindred1_mendelian_validation.py)
supply the roles and archived arrays. Study 1 imputed people separately
with GLIMPSE2, then merged the calls. Its [daughter and comparison records](../01_viking_age_pilot/outputs/c1_ena_provenance.tsv)
include the daughter originally aligned to GRCh38. Study 1 mapped her
observations to GRCh37. Its [other family records](../01_viking_age_pilot/outputs/k1_ena_provenance.tsv)
include the original public index identifiers for the father and son.
The father and son have five-person autosomal calls only on chromosomes
14 and 22. The three-person calls cover all autosomes. Where the archives
overlap, the first three samples, markers, map, frequencies, genotypes
and probabilities must agree exactly.

The [Study 1 roster](../01_viking_age_pilot/outputs/viking_roster.tsv)
identifies VK20 and wes056 as different primary individuals, recorded male
and female with mitochondrial groups H6c and V. Their localities and master
identifiers differ. The daughter's skeletal code field supplies no further
identifier. Their [prior cross-site record](../01_viking_age_pilot/outputs/cross_site_candidates.tsv)
passed the duplicate review and carries no AADR family annotation for
the pair. The other three people are identified through the public family
study and their distinct runs, with sex checked against sequence coverage.
This analysis reuses the previous relationship review. It makes no new
claim about identified relatives.

## The public alignment

The request for the father's published alignment index returned an
854-byte directory listing. The expected index is 8,983,184 bytes with
MD5 `0544ac73a9764200ae49adc716bfa01d`. That retrieval remains unresolved.
Neither the listing nor the public index was used for these counts.

[The range downloader](fetch.py) reads the first 65,536 bytes and the
half-open byte range [1,390,000,000, 1,780,000,000) of the coordinate-sorted
ERR16680394 alignment from the European Nucleotide Archive. The 48 parts
total 390,065,536 bytes. The source BAM is 27,616,778,573 bytes with
catalogue MD5 `5db9f67db07a0290541af677bd27220f`. We did not retrieve
or verify the full file. The hashes apply to the exact ranges received.

[The reader](reads.py) verifies each complete compressed block by gzip
checksum and size, discards incomplete boundary records and validates the
reference, record sizes and ordering. The [local slice](outputs/slice.tsv)
contains 8,909,257 records from chromosome 1, bases 164,799,872–206,743,529.
The analysis uses 165,000,000–205,000,000 inclusive. An index built for
this slice is valid only for the slice. Both [Study 1 read summaries](../01_viking_age_pilot/outputs/k1_mbv190_chr1_and_clean_qc.tsv)
for chromosome 1 must reproduce before reporting new results.

For the [depth supplement](DEPTH.md), the first eight bytes of SHA-256
on the ASCII string `Study13|` followed by the query name are interpreted
as a big-endian integer. Retain the template below the requested fraction
of the unsigned 64-bit range. The same template remains together across
positions. Quality, duplicate, read-end and allele filters are constant.

## Full replay

Use Python 3.11 with the [recorded packages](outputs/versions.tsv) and
curl with FTP range support. Set `ARCHIVE` to the directory containing
Study 1's `full111_ch1.h5` through `full111_ch22.h5`, plus `anc5_ch14.h5`
and `anc5_ch22.h5`. Set `GENOTYPES` to its `viking_aadr_2m.npz` and
`MARKERS` to the public `v66.p1_2M_compatibility.aadr.patch.PUB.snp`.
These are the exact archived inputs in the manifest. Generating new
imputations would require separate assessment. Use a fresh output
directory and retain any incomplete transfers for resumption.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B fetch.py work/ranges
nice -n 15 python3 -B reads.py work/ranges "$ARCHIVE/full111_ch1.h5" work/slice
nice -n 15 python3 -B run.py --prior ../01_viking_age_pilot \
  --archive "$ARCHIVE" --genotypes "$GENOTYPES" --markers "$MARKERS" \
  --ranges work/ranges --counts work/slice/counts.npz --out work/replay
python3 -B verify.py work/replay
```

The bounded transfer took 119.5 seconds including retries. Actual transfer
rates can vary. The public byte ranges, temporary alignment and genotype
arrays stay outside version control. A second extraction and full replay
from the same local ranges reproduced all 17 tables byte for byte.
As a separate check, enumerating the alleles each observed parent could
pass at each site reproduced the primary child and sibling counts for
both parental directions on both chromosomes. In temporary copies of the
tables, changing a candidate score, an agreement count or a top-five
recovery count caused the offline checks to fail in each case.

## Reading the scores

[The family calculation](family.py) checks its two-input function against
all combinations of possible parental gametes, including abstentions.
The genotype probability for the assigned dosage is used for inference.
Study 1's original maximum-probability rule remains confined to the two
reproduction checks. The sparse marker masks use the floor of the genetic
map in centimorgans, NumPy's default generator seeded with 130000 plus
the chromosome number, and shared nested draws for the whole family.

[The search](search.py) joins the public Allen Ancient DNA Resource (AADR)
by unique GRCh37 position and exact unordered alleles. A two in the packed
array means two copies of the first listed allele. A zero means two copies
of the second. We take one observation per such call and omit the other
codes. For [orientation checks](outputs/orientation.tsv), the observations
matched 147,744 of 148,068 confident homozygous calls in VK20 and
345,849 of 346,663 in the daughter.

At each usable position subtract the fraction of other candidates agreeing
with the specified allele from the candidate's own zero-or-one agreement.
The baseline uses the daughter's homozygous positions. Let their sum be
H over h observations. Let P be the corresponding sum for the predicted
paternal allele at d distinguishing positions. The maternal sum is −P.

- The direct score is H / √h.
- The family score is (H + |P|) / √(h + d).

For both scores require at least five other observations at a site and
at least 30 observations of each type per candidate per interval. Count
ties within numerical tolerance against the target. The recorded
[quarter sums](outputs/scores.tsv) cover every candidate in the selected
intervals and VK20 in background tiles. A direction must agree across
both halves, each omission of one quarter and the transversion sum with
at least six observations. The [rank table](outputs/ranks.tsv) also records
the number of usable candidates and how many passed that stability check.
Background tiles span full 12-centimorgan bins from multiples of 12 on
each chromosome, excluding overlap with any prior ancIBD v0.8 interval
between the daughter and VK20, including short intervals. Their boundaries
use the outermost archived markers in each bin. No score is a calibrated
probability of kinship.
