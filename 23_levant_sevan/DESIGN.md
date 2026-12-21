# Do Levantine and Lake Sevan lineage matches also show excess autosomal sharing?

## Comparisons fixed before autosomal scoring

The [five-panel sweep](../22_network_sweep/README.md) identified 51 pairs
with matching paternal or maternal branches whose possible birth years
come within 180 years. All 51 involve the Bronze Age Levant. We know
their labels, dates and recorded family affiliations, and the recoveries
in previous regional studies. The three earlier cross-panel screens in
Study 22 did not score these pairs. We now ask whether any qualify as
genome-wide leads, how many have a reproducible segment and how the
scores compare with alternatives at the same sites.

Use the [public AADR v66.p1 files](https://doi.org/10.7910/DVN/FFIDCW),
the [Study 4 Bronze Age selection](../04_eastern_mediterranean/levant/bronze_age/DESIGN.md)
and the [Study 14 Lake Sevan selection](../14_south_caucasus/lake_sevan/DESIGN.md).
Both retained one eligible assay per master identifier with at least
50,000 autosomal markers. The Levantine sample covers Israel, Jordan,
Lebanon and Syria at mean dates between 2000 and 1200 BCE. The Lake Sevan
sample covers Gegharkunik Province at mean dates between 1500 and 800 BCE.
The [source manifest](outputs/inputs.tsv) pins the archive and the original
rosters at revision d9f9eaadc44674b64d11a805f709212d2572afcb.

* Score **all 3,536 pairs** of the 68 Bronze Age Levantine people and 52
  people around Lake Sevan, keeping the 51 as the principal follow-up.
  Test the other 3,485 regardless of labels and dates. Missing or flagged
  labels supply no negative evidence. Retain all six comparisons between
  the two recorded Megiddo brothers and I15732, I15733 and RISE423, plus
  all three with I3966 from Hazor, even when the finer Y branches differ.
* Preserve the [Study 22 definition](../22_network_sweep/DESIGN.md).
  An exact or nested label must match directly. With an age allowance
  of 0–100 years the 180-year rule admits burial gaps up to 280 years.
  Report the actual gaps separately, with bands of overlap, 1–50, 51–100,
  101–280 and over 280 years. Distinguish pairs with two direct dates,
  context dates and dates informed by relatives. Keep both sets of
  [Lake Sevan source dates](../14_south_caucasus/lake_sevan/outputs/source_review.tsv)
  visible where they differ. Withhold site inference for I18478, the
  previously reviewed burial with two codes. Distances use the archive
  coordinates, a spherical Earth of radius 6,371 km and no assumption
  about a travel route.
* Use all eight [Levantine](../04_eastern_mediterranean/levant/bronze_age/outputs/controls.tsv)
  and seven [Lake Sevan](../14_south_caucasus/lake_sevan/outputs/relationships.tsv)
  recorded pairs as positive controls. Report recovery of the four
  Levantine first-degree pairs and two Lake Sevan mother–son pairs
  separately. The remaining nine have uncertain second- or third-degree
  labels. A missed first-degree control limits interpretation of a
  negative result. These controls do not establish cross-region sensitivity.
* In the broader reference fit only, keep the two later registered
  Qornet ed-Deir people and all 104 comparisons with Lake Sevan apart
  from the Bronze Age study. Include their recorded relationship as
  a control. This accounts for the remaining Levantine match among
  the 77 Eastern Mediterranean–Lake Sevan pairs. Six others involve a
  person at Osijek and fall outside the geographic question.

## Evidence and checks

Check the [283-person reference roster](outputs/people.tsv) against the
four archive hashes, source index and study rosters. Check assay and
master identifiers, skeletal code at each locality, libraries, molecular
sex, Y and mitochondrial assignments and archive family records. Across
all 22 autosomes compare per-chromosome mismatches with the median across
different recorded families. Hold missing chromosomes and any pair whose
maximum relative mismatch is at most 0.65. Stop on any unexpected alert.
Keep the [previously reviewed Liarsang-Bon twins](../20_middle_east/DESIGN.md)
outside the comparisons. Check published kinship and specimen tables for
any qualifying cross-region lead before suggesting novelty.

Use the existing [regional scanner](../20_middle_east/score.py) and
[decision rules](../03_adaptive_kinship/METHOD.md) unchanged. The primary
fit uses all 22 autosomes and the 120 people in the two target samples.
Repeat with chromosome 18 omitted and then with the same omission in the
283-person Study 20 neighboring reference panel. That panel adds 26
historical Levantine and 137 Middle East profiles. Chromosome 18 informed
earlier historical searches. Separate the effects of chromosome removal
and background selection. Require the last fit to reproduce the original
six training and validation records. The fits reuse observations.

Require at least 3,000 overlapping markers including 600 transversions,
stable cross-fitted predictions and the scanner's identity, damage and
allele-orientation checks. Count a genome-wide lead at standardized
mismatch deficits of at least 4.43 overall and 2 on transversions, with
overall observed mismatch at most 95% of expectation. Retain passing
leads regardless of segment evidence. Report the subset with a common
12-centimorgan interval in the all-marker and transversion scans recurring
in at least 11 of 20 priority draws. Check equal-density draws, common
positions across fits and residual mismatch after dropping the selected
chromosome at fixed expectations. Retain recurrent intervals outside the
thresholds and wider scores of at least 1.5 overall and 0.5 on transversions
after quality checks as exploratory results only.

For context, rank the 51 by each score against all scored Bronze Age pairs.
Compare each with alternatives holding either person fixed. Replace the
other person with someone from a different recorded family at that same
site. Require the same birth-window overlap category (overlap or 1–180
years), a mapped label for both people in the same system, no match in
that system and marker overlap within a factor of two for both marker
sets. Exclude ambiguous sites and report missing comparisons. Compare
the scores with the median for each available set, averaging the two
directions within each pair. Report separately the effect of omitting
ASH033, whose broad N label accounts for 17 matches. This descriptive
check shares people and observations across rows and supplies no
independent significance test. A match on a branch cannot date an
ancestor. The autosomal screen tests close kinship within its coverage.
A negative result leaves deeper shared ancestry open.

Run two sequential low-priority passes with 12 and nine workers, reversing
task order in the second. Allow 3–6 minutes of machine time and less than
3 GB of temporary storage. Compare every measurement table byte for byte.
No new pedigree, network link or change to the registry follows automatically.

## Supplemental Y read check

The autosomal results are known at registration of this separate check.
None of the 51 pairs qualified. For the nine E-branch comparisons specified
above, ask what evidence the public reads contribute about the resolution
of the reported labels. Freeze the [six alignment accessions and two
indexes](outputs/alignments.tsv) from the European Nucleotide Archive
before examining bases. Use the Yleaf GRCh37 marker and tree files
[pinned by Study 21](../21_lineage_branches/outputs/inputs.tsv). Include
all nodes on each reported path up to and including E-M84. Keep single
base changes at unique branch and allele assignments between positions
2,649,521 and 59,034,049. Collapse marker synonyms at the same position.

Prefer whole-file size and MD5 verification for the small Levantine
files. Use a verified index for the two indexed Armenian alignments.
For large unindexed coordinate-sorted files permit a contiguous suffix
through the file end starting before the first Y record. Require an
intact header, verified byte offsets and total size, a preceding mapped
chromosome, complete compressed blocks, nondecreasing reference order
and an end marker. Check reference name and length, sample and library
identifiers, retain SHA-256 for downloaded data, and distinguish partial
retrieval from whole-file verification. Report any unavailable specimen
separately. No partial Y coverage from an interrupted download qualifies.

Use the Study 21 filters, requiring primary mapped reads without duplicate
or quality flags, mapping quality at least 30 and below 255, base quality
at least 30 and three aligned-read sequence positions clear of both ends.
Count one observation per fragment name and position, keeping disagreements,
other bases and absent data separate. Tabulate derived and ancestral states,
jointly covered sites and differences for each pair, separately on
transversions. Include the documented brothers as a consistency check.
A single base and missing coverage cannot establish or exclude a finer
lineage. The archive calls and alignment evidence can share the same
underlying reads. Keep the original assignments and all autosomal
decisions unchanged.

### Identity amendment before base comparisons

The two submitted files named for I10769 and I10770 carry read group
IDs for libraries S10270 and S10359. Withhold both from the Y comparison.
A header search in the [same archive project](https://www.ebi.ac.uk/ena/browser/view/PRJEB37057)
found the expected sample and library names in files named for I10263
and I10270. The person column in the [additional accessions](outputs/extra.tsv)
denotes the hypothesis from each header. Preserve the original filenames
and archive calls. No cause for these discrepancies is assumed.

Check all five Levantine files against the 68 archived Levantine assays.
Use records beginning in the first 2.5 million compressed bytes, the
same read and base filters as above and one unanimous observation per
unique biallelic autosomal position. Compare only homozygous or
pseudo-haploid calls. Rank by mismatch proportion with at least 1,000
comparable positions including 100 transversions. Admit a candidate
brother only if his sample and library IDs agree throughout the header,
his archive row ranks first overall and on transversions, and the
transversion mismatch fraction is at least 0.03 below the runner-up.
Require the same DNA check for Hazor using library IDs embedded in the
read groups. Retain every comparison including low coverage rows. This
tests file correspondence to the archive and cannot establish the chain
of custody before sequencing. Apply the original coverage and quality
rules to any admitted Y comparison.
