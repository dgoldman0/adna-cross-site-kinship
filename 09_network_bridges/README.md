# Study 9. Can the historical networks connect?

**No comparison qualified to join the Mediterranean and Erfurt–Tàrrega panels.**
We tested 2,992 pairs directly for shared DNA. Eight reached the wider screen,
four of them within 200 years by mean date. None reached the ordinary genome-wide
threshold or passed the segment test. All four known family controls passed both.
Only two comparisons could have connected existing groups within the primary
date band of 200 years between mean dates.

[Registered design](DESIGN.md) · [Results by date and type of connection](outputs/summary.tsv) ·
[Group comparisons and wider selections](outputs/review.tsv) ·
[Network searches](outputs/networks.tsv) · [Sources](outputs/inputs.tsv)

## What a direct search adds

Following existing links through a third person can identify comparisons inside
a connected group. Only an observation from outside that group can connect it
to another. We used the integrated network of 507 historical people to identify
the groups. Its 180 measured pairs formed 17 groups of at least two people,
leaving 403 people with no measured neighbor. The first direct search addressed
one boundary in this network. It covered the 8 people exclusive to the Mediterranean
panel and the 375 exclusive to the Erfurt and Tàrrega study, which includes
historical comparison samples from many populations. Four people common to both
studies remained in the analysis once each.

| Possible connection under the main links | Pairs | Scored | Scored within 200 mean years | Wider screen, all dates |
|---|---:|---:|---:|---:|
| Two people without links | 2,436 | 2,429 | 352 | 7 |
| One person joining an existing group | 537 | 536 | 87 | 1 |
| Two groups joining | 27 | 27 | 2 | 0 |
| **All** | **3,000** | **2,992** | **441** | **8** |

All 27 possible joins between groups involved the same man from Qornet ed-Deir
in Lebanon, QED-2. Of these, only his comparisons with I33809 and I33893 from
Hvar, Croatia, fell within 200 mean years. The pairs shared 415,544 and 468,297
observed markers respectively. Both comparisons gave mismatch rates close to
the fitted background. The data thus provide little direct evidence about
how frequently *other* families might connect across these studies.

The [comparison register](outputs/plan.tsv) distinguishes earlier evidence
from search coverage. The earlier four-origin Mediterranean screen recorded
750 of the pairs and tested 66 for segments. Across the archived tables we
located segment measurements for 176 distinct pairs and other individual
screen records for 636 more. Another 1,504 appeared within an earlier
search roster. For 684 we could establish neither from the checked records.
Only three of those 684 fell in the primary date band. Absence from a
results table cannot establish that a pair has never been tested.

## What the extended search changed

The [third-person search](outputs/questions.tsv) ran on the primary network
and on a separate version with four shorter, exploratory links from the
Erfurt and Tàrrega study. The additional links changed which people belonged
to groups. They left the set of 3,000 direct comparisons identical, so the
same genomic measurements answer both versions.

| Network | Pairs suggested through a third person | Possible group joins | Within 200 mean years |
|---|---:|---:|---:|
| Primary links | 251 | 27 | 2 |
| With shorter links | 268 | 32 | 5 |

The three additional close-in-time comparisons were QED-2 against a person
from Vranas, Greece, and two from Rome. None reached even the wider screen.
All 17 [new indirect comparisons](outputs/endpoints.tsv) fell outside
the primary date band and within the Erfurt and Tàrrega study panel.
Three had [archived direct tests](outputs/archived.tsv), all below the
segment threshold. The other 14 remain unresolved here. Including the supplementary
Pacific family records and leads raised the two totals of indirect comparisons
to 255 and 272. The Pacific profiles stayed outside the genomic fit.

The shorter-link comparison is a sensitivity check. We used the evidence
for adjacency alone because the source studies use different maps. The
search ranks possible intermediaries. Deciding how the three people might
be related requires a [separate pedigree analysis](../08_joint_pedigrees/README.md).
We made no inference about a continuous inherited stretch across maps. With no new
qualifying edge, repeating the third-person search produced no further
comparisons. The portable networks remain unchanged.

## One known link makes a difference at Hvar

The four [control pairs](outputs/results.tsv) all passed the genome-wide
screen and had a stable segment. The stricter rule for adding an edge admitted
three. The difference came from the number of comparable pairs.

| Control pair | Priority votes out of 20 | Density votes out of 20 | Matched pairs | Matched pairs as strong | Automatic admission |
|---|---:|---:|---:|---:|---|
| QED-2 and QED-7 | 20 | 20 | 19 | 0 | Yes |
| I33886 and I33888 | 20 | 20 | 51 | 0 | Yes |
| I33886 and I33810 | 20 | 20 | 14 | 0 | No |
| I33809 and I33893 | 19 | 20 | 24 | 0 | Yes |

For I33886 and I33810 the best attainable rank was 1/15, or 6.7%.
The top 5% requirement needs at least 19 [matched pairs](outputs/references.tsv).
This is a limit on the precision of the comparison. The observed segment
survived all 20 selections under both sampling schemes.

As a diagnostic we supplied both recorded relationships to I33886 separately
from the automatic result. The search then proposed comparing I33810 with
I33888. In the [earlier survey](../04_eastern_mediterranean/network/baseline/diaspora_survey/outputs/evidence.tsv),
those two people had 54.2 centimorgans (cM) of overlapping all-marker and
transversion calls. On chromosome 5, all three pairwise calls covered the
[same 24.99 cM](outputs/hvar.tsv) from 48.42 to 73.41 cM. We calculated
the overlap entirely within that earlier survey. Its two documented links
each passed the automatic rule there with 64 comparison pairs available.

The outer pair's strongest 12 cM window recurred in only 5 of 20 priority
draws. The density control gave 14 of 20 at a different position. The
earlier survey had already measured the pair. This example shows how a
documented link can preserve a useful question when the reference sample
is small. Neither the overlap nor the two recorded relationships determine
which copies of DNA the three people shared or their exact family tree.

## Interpretation and checks

The [public roster](outputs/people.tsv) includes 381 archive profiles and
six public Tàrrega profiles. The prior quality review covered the human
reference build GRCh37, assay, contamination and release status. It includes
warnings and missing estimates. We excluded chromosome 18 from discovery
because it influenced the original Mediterranean selection. The remaining
705,553 markers included 119,664 transversions. Adaptive adjustment reduced
[withheld prediction error](outputs/quality.tsv) in all six comparisons
with the flat model. The earlier panels supplied the same underlying calls,
so agreement across searches would provide no independent replication.

We held eight comparisons involving damage-restricted DA27 out of scoring.
Two other people have inconsistent archive dates. GRO021 has a mean of
825 CE and a range of 850–1000 CE. RKF074 has a mean of 625 CE and a range
labelled 600–650 BCE. Their 16 comparisons retain measurements with historical
interpretation on hold. Beyond the primary band another 51 pairs have overlapping
date ranges, of which 48 were scorable. None reached the wider screen.

The [pair scores](outputs/scores.tsv) record genome-wide selection separately
from the direct segment test. The ordinary screen requires standardized
scores of at least 4.43 for all markers and 2 for transversions, with at
least a 5% mismatch deficit overall. The wider screen uses scores of 1.5
and 0.5 respectively. Six of the eight wider selections failed the
allele symmetry check. The other two exceeded both allele baselines but fell
short of segment support. The processing label `genome` in the allele column
describes that segment outcome. Use the `ordinary` column to identify an
actual genome-wide selection. Low power, distant generations and unsampled
intermediaries can all leave a family connection undetected.

## Reproduction

The [design](DESIGN.md) was committed as `10512e6` before scoring. The
[run checksums](outputs/run.tsv) identify the code, prepared records and
eight compact measurement files checked against the compute host. The
`forward_sha256` column preserves the original checksums and `sha256` covers
the replay. A separate [manifest](outputs/sensitivity_inputs.tsv) identifies the shorter-link panel
and Pacific context. From this folder, run the offline checks with Python
3.11 or later. They use only the standard library and the tracked study files.

```sh
python3 -B verify.py
```

To reproduce the portable projection and replay the network engine, set
`COLLECTION` to the directory of portable release
`add7d28e28619631fba24c0274b47adf4f9641af4f0a1131ac38aed948b55e90`.
Set `ENGINE` to the Genetic Network Discovery checkout at `9ee4489`. The
second verification compares all third-person paths from the engine to an
independent enumeration of every open two-edge path.

```sh
PYTHONPATH="$ENGINE" python3 -B verify.py --collection "$COLLECTION"
```

For a full replay use a separate checkout, the public historical matrix
identified in the input manifest, NumPy, SciPy, GCC and G++. Set `MATRIX` to
that archive. The program checks its hash, identifier order and four marker
arrays before analysis. Use a fresh destination for each computation.

```sh
python3 -B plan.py "$COLLECTION/merged.jsonl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B score.py "$MATRIX" --workers 4 --reverse --out work/replay
for file in work/replay/*.tsv
do
    cmp "$file" "outputs/$(basename "$file")" || exit 1
done
python3 -B evaluate.py
PYTHONPATH="$ENGINE" python3 -B network_check.py "$COLLECTION"
python3 -B followup.py
python3 -B verify.py
```

The initial GEEKOM run took 60.4 seconds with four workers. Reversing the
order of the segment tasks took 64.9 seconds and reproduced every numerical
result. The replay writes `NA` in the previously empty fields of the eight
damage exclusions. Both runs checked marker and mismatch counts by direct
enumeration for all 3,004 planned comparisons
including the controls. The separate [22-chromosome identity audit](outputs/identity.tsv)
flagged all seven technical repeats and none of the targets. The computation
also measured 86 additional matched comparisons for the four joint positives.
The offline audit checks the two selection schemes, rank denominators,
chromosome omissions and graph changes without recalculating genotype scores.
