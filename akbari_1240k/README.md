# Akbari capture genotypes on the historical marker grid

The full capture cohort is available for kinship research. Every profile
has observed calls across all the autosomes. Some people appear to be
represented in earlier studies under different names. Their records stay
separate pending identity review.

## Cohort and coverage

The [Harvard Dataverse release](https://doi.org/10.7910/DVN/7RVV9N)
contains 16,339 rows in the unimputed TGENO file. The roster label
`NewAncientSample` includes 71 shotgun samples. To isolate the 9,426 new
capture assays, the import uses the genetic identifiers classified as
`4. New sample (capture)` in [Akbari et al., Supplementary Table 1](https://doi.org/10.1038/s41586-026-10358-1).
It retains the 1,361 assays outside the authors’ unrelated subset so that
relatives remain available for study.

The [capture roster](outputs/capture.tsv) connects those assays to
17,880 libraries in Table 3 and to the corresponding runs in the
[European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB106907).
For 56 assays, at least one library lacked damage correction. Any kinship
analysis involving these assays needs a separate transversion screen.
The public region and mean date cannot identify a burial site or community.

The source map matches the AADR v66.p1 1240K map byte for byte. Of
1,150,639 autosomal markers, [711,580](outputs/markers.tsv) match the
historical grid in position, name and ordered alleles, including 139,195
transversions. The other columns of the 1,243,531-marker grid remain
missing. [Observed calls per assay](outputs/coverage.tsv) range from
136,265 to 708,610, with a median of 635,957.5. The separate
[control assay R42.SG](outputs/control.tsv) agreed with the historical
panel at all 699,433 jointly observed markers.

## Identity review before joint use

The [reference collection and source hashes](outputs/inputs.tsv) identify
the exact Genetic Networks release used here. After excluding 3 retired
and 76 held records, the comparison covered 14,399 reference profiles.
The [identity check](DESIGN.md#identity-review) used 704,968 markers
after removing the standard regions on chromosomes 6 and 8 and positions
without any observed capture call.

| [Comparison](outputs/identity_counts.tsv) | Pairs tested | Assessable | Too sparse | Flagged |
|---|---:|---:|---:|---:|
| Within the capture cohort | 44,420,025 | 44,420,025 | 0 | 0 |
| Against the historical panel | 135,724,974 | 135,715,548 | 9,426 | 55 |

Every [sparse comparison](outputs/identity_sparse.tsv) involved
`Ash133.SG`, with only one assessable chromosome. All 55 [flagged pairs](outputs/identity_audit.tsv)
met the mismatch threshold on all 22 chromosomes. The [counts in both
directions](outputs/identity_chromosomes.tsv) agreed for every pair.

Of the 42 pairs sharing an individual identifier, 35 also share an assay
identifier. All 35 and two further pairs agreed at every joint call.
The remaining five pairs had differing calls. Another 13 pairs surfaced
only through the genotype comparison.

The [review table](outputs/identity_review.tsv) preserves both sets of
labels. Reported sex agrees in 54 pairs and is unknown on one side in the
other pair. In 47 pairs the records share a mitochondrial label. Two pairs
have labels of differing specificity and six lack a reference label.
Table 3 gives no Y-chromosome haplogroups for comparison.

For a joint screen, set aside the 55 entries in the review table’s
`capture` column. This leaves 9,371 assays without a flag in the comparisons
above. The source panel preserves all rows under the prefix `akbari4:`.
The import makes no registry changes or kinship assignments.

The [kinship screen](screen/README.md) compares those 9,371 assays with
historical profiles and separately tests every pair among all 9,426 captures.
The [North Africa follow-up](north_africa/README.md) examines possible
relatives of people buried at Carthage and distinguishes kinship within
the southwest group from wider genetic affinity with the Maghreb.
The [study of I34375](https://github.com/dgoldman0/jewish-genetics/tree/b93c56acee0441bc04b86715c764a56eead0c2e6/se_2075bp_cohort/i34375) asks whether his genetic matches
in medieval Jewish communities point to a particular family. It also
traces the strongest leads from Norwich and Erfurt in public modern samples.
The [unrestricted backward search](backward/README.md) follows stretches
shared by modern participants through the Akbari captures across all
regions and periods.

## Reproduction

From this directory, run `python3 -BS verify.py` to check the tracked
tables offline. Rebuilding the [packed panel](outputs/bundle.tsv)
requires Python 3.10 or later, NumPy, SciPy and the following inputs.

| Environment variable | Input |
|---|---|
| `REGISTRY` | Genetic Networks checkout with the [specified collection and genotype bundle](DESIGN.md#assay-and-marker-checks) |
| `DISCOVERY` | [Genetic Network Discovery source](https://github.com/dgoldman0/genetic-network-discovery/tree/c8ce6a219d297095e39413d5c6535008dccb0912) with Adaptive Kinship 0.6.0, Genetic Kinship 0.2.7 and Discovery 0.10.0 |
| `INPUTS` | Download directory containing the public AADR v66.p1 files `v66.p1_1240K.aadr.patch.PUB.snp` and `v66.p1_2M_compatibility.aadr.patch.PUB.ind` |
| `ANNO` | Path to `v66.p1_1240K.aadr.PUB.anno` |

Run `bash reproduce.sh full work/full` with a fresh destination. Set
`PYTHON` to select the interpreter and `COUNT_BACKEND=rocm` to use the
tested GPU backend in place of the default NumPy counts. The script
fetches missing public inputs, verifies the files and writes the genotype
bundle under `work/full/capture_panel/`. The compact records go into
`work/full/outputs/`.

If Dataverse returns HTTP 429, open the [genotypes](https://dataverse.harvard.edu/file.xhtml?fileId=13596747),
[roster](https://dataverse.harvard.edu/file.xhtml?fileId=13596743) or
[map](https://dataverse.harvard.edu/file.xhtml?fileId=13596746) in a
browser. Choose **Access File** and **Original File Format**. Save each
under `INPUTS` with the stem `akbari_2026_v4_1240k` and the corresponding
extension `.geno`, `.ind` or `.snp`.

The full run checks [26 independently archived byte ranges](ranges.tsv)
against the complete file. For a smaller test with the other inputs already
present, `bash reproduce.sh ranges work/replay` reads
`akbari_2026_v4_1240k.header48.bin` and the files
`records/<genetic_id>.tgeno_record.bin` under `INPUTS`. This tests 25
capture assays and the control.
