# Akbari capture data on the historical marker grid

How much observed genotype data can we recover for the newly reported
capture cohort, and which records need identity review before joint use?
The unit of intake is an assay. A shared identifier can reveal a repeat
assay, and different identifiers can still refer to the same person.
This intake produces a source panel for that review.

## Cohort and provenance

Use the [Harvard Dataverse release](https://doi.org/10.7910/DVN/7RVV9N)
version 4.0 and the [public supplementary tables](https://doi.org/10.1038/s41586-026-10358-1)
of Akbari et al. Select every row classified as a new capture sample
in Table 1 by exact genetic identifier, in the original TGENO order.
Distinguish the new shotgun samples, previously reported individuals
and modern references. Keep people outside the authors' unrelated subset
because their exclusion would select against relatives.

Match each capture library to Table 3 and the assay to the public run
in [PRJEB106907](https://www.ebi.ac.uk/ena/browser/view/PRJEB106907).
Preserve Table 1's individual identifier even when it differs from the
assay stem. Retain reported mitochondrial labels, molecular sex, treatment,
mean coverage, broad region and mean years before 1950. Use unknown sex for
conflicting or indeterminate calls. Keep all distinct mitochondrial labels
for review. A mean date supplies no interval. Region and date alone cannot
establish a common site, a cultural affiliation or a cross-site relationship.

## Assay and marker checks

Verify the release file sizes, checksums, 48-byte header, row order and
308,254-byte records. Require the complete genotype file for a full import.
A partial replay may use independently archived byte ranges only if the
source row, coordinates, length and SHA-256 all agree. Report its denominator
separately. Never fill an absent person's row with missing genotypes.

Use the complete 45-panel companion of Genetic Networks collection
`5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2`,
bundle `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33`.
Verify the binding, screen assay and master identifiers with Discovery,
and exclude retired and held rows from reference comparisons.
Compare identifiers against the full registry and AADR v66.p1 separately.
Flag matches on either identifier, preserving both sides for review.

Align unique autosomal positions on GRCh37. Require identical marker names
and ordered alleles at shared positions. Retain strand-ambiguous pairs only
on the exact AADR v66.p1 1240K map verified by file digest. Leave all other
target columns missing. Reject heterozygous calls in the pseudo-haploid
panel. Count observed markers and transversions for every imported row,
including sparse profiles. Check the high-bit-first decoder against R42.SG,
a previously published shotgun assay also in the verified bundle. Require
at least 20,000 joint calls across all 22 autosomes and 99.9% agreement.
Exclude this control from the capture panel.

## Identity review

Before combining panels for inference, run Discovery's independent
22-autosome identity check within the incoming sample and against eligible
registry profiles on the shared grid. Keep identifiers source-specific.
Use the standard chromosome 6 and 8 exclusions and at least 30 joint calls
per chromosome. Review pairs with at least 12 assessable chromosomes, a
median mismatch rate at most 0.65 times the chromosome baseline and ratios
at most 0.65 on at least three quarters of assessable chromosomes. Require
both directions and review sex, available mitochondrial and Y labels,
assays and prior evidence before resolving any repeat. Preserve all prior
holds. Neither sparse comparisons nor an absent identifier clear a person.

Any library without damage correction requires transversion replication
in a subsequent kinship study. That study must also check published families
and assess marker substitution classes. No relationship, date interval,
site assignment or registry change follows from this intake.
