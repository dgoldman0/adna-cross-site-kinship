# Kinship candidates within the Akbari captures and across historical panels

Studying the Akbari cohort on its own uncovered possible relatives that
the joint screen missed. It also narrowed the largest group of apparent
relatives. Several new profiles show genetic links to multiple members of
previously studied families. Even records with identical genotypes can carry
different dates, so the chronology of each proposed connection needs review.

## What changed when the reference population changed?

The [joint screen](DESIGN.md) already included every pair among the
9,371 captures left after [identity review](../README.md#identity-review-before-joint-use).
It estimated the mismatch rate expected for each pair from 7,918 historical
profiles. The [Akbari-only screens](INTERNAL.md) used 7,965 eligible
members of the authors’ unrelated subset to estimate that rate. All 9,426
captures participated in these screens, including the 55 with possible
historical counterparts. They appear only once apiece in each internal run.

| [Comparison](outputs/pools.tsv) | Markers | Pairs tested | Adequate overlap | Primary leads | Stricter subset |
|---|---:|---:|---:|---:|---:|
| Joint, within Akbari | 704,968 | 43,903,135 | 43,903,135 | 16,821 | 1,750 |
| Akbari only, shared map | 704,968 | 44,420,025 | 44,420,025 | 7,169 | 1,476 |
| Akbari only, original map | 1,139,235 | 44,420,025 | 44,420,025 | 7,114 | 1,470 |
| Joint, Akbari against 14,399 historical profiles | 704,968 | 134,933,029 | 130,028,557 | 733 | 32 |

On the same 43,903,135 pairs and markers, [both screens](outputs/agreement.tsv)
nominated 7,127 pairs. The Akbari fit alone nominated 19 and the historical
fit alone nominated 9,694. Changing the background changes both the expected
mismatches and the calibration of the scores. Of the 9,694
exclusive to the historical fit on this map, 4,530 had an all-marker
mismatch ratio between 0.970 and the cutoff of 0.975.

Across all captures, using the original map added 105 primary leads and lost
160 relative to the shared map. Among the 516,890 comparisons involving a
capture held out of the joint analysis, the two internal runs nominated 23
and 24 pairs respectively. These comparisons stay separate when counting
gains over the joint screen.

## Which additional pairs have segment support?

Among the people in all three screens, the Akbari fits added [44 distinct
primary leads](outputs/recovered.tsv) relative to the joint fit. Twelve
appeared on both maps, seven only on the shared map and 25 only on the
original map. None met the stricter genome-wide rule. Two more pairs
already on the joint primary list reached the stricter threshold only in
the internal analyses. The [scores in every fit](outputs/changes.tsv)
include the ones below each cutoff.

When tested directly, 21 of the 44 passed the segment and chromosome
checks on the original map. Nine showed overlapping intervals on both
Akbari-only maps. Eight also showed overlapping intervals with historical
peers. Across the [ten intervals for these eight pairs](outputs/overlap.tsv),
the physical span shared by the three fits covered 52–99% of their union.
The spans use the outermost observed positions and can include masked gaps.
The fits share observations, so this agreement measures sensitivity to
the choice of map and peers.

All eight missed the joint primary cutoff solely because their all-marker
mismatch ratios exceeded 0.975. For example, `I10584.AG` and `I13004.AG`
had a ratio of 0.97521. Once selected, they showed consistent sharing on
chromosome 10. Four of the eight reached the primary threshold on both
internal maps, one only on the shared map and three only on the original
map. Taking the union before follow-up preserved all eight.

Both pairs that changed only at the stricter threshold also showed
overlapping intervals across the three fits. One, `I35815.TW` with
`I35818.TW`, illustrates a limitation. The two have the southwest region
code, but all 30 peers on the original map came from the east or southeast.
Their mean dates differ by 1,385 years. The peer selection and the dates
both need scrutiny before inferring kinship.

## Groups and historical connections

After setting aside [eight pairs for further identity review](outputs/identity_review.tsv),
[1,456 pairs](outputs/shared.tsv) met the stricter rule in all three runs.
They connect 1,756 profiles in [652 groups](outputs/components.tsv).
The largest group in the joint fit comprised 124 profiles and 443 nominated
pairs in the broad southwest region. Requiring agreement across fits left
a largest group of 57 profiles and 164 pairs. A chain of candidates can
join separate families, especially where population structure affects
many pairs together.

All 1,456 pairs share a broad region, 971 share a reported mitochondrial
label and 1,118 have the same mean date. None of these features entered
the nomination rule. In 1,453 pairs at least one member falls outside the
authors’ unrelated subset. That subset also helped fit the internal models,
so the agreement is partly dependent. Fifteen pairs involve at least one
library without damage correction.

Of the [32 stronger historical leads](outputs/historical.tsv), 28 passed
the numerical follow-up, including four with a damage flag. Two pairs failed
the chromosome omission test and two lacked a qualifying interval. Eight
captures have a strong lead into a [previously connected group](outputs/family_context.tsv).
For example, `I23941.AG` reached the primary threshold with three members
of a [family buried at Bagheri-Tchala](../../24_beniamin_noratus/STANDARDS.md)
in Armenia’s Lori Province. The label `lake_sevan` identifies the comparison
panel. The two stronger matches, `I14065.AG` and `I14619.AG`, are recorded
as brothers. The third, `I14617.AG`, was the son of `I14619.AG`. Both
comparisons with the brothers passed the numerical follow-up, with all
30 comparison profiles drawn from Armenia. The dates of both
brothers depend on relatives. These results justify reviewing the family
together. They leave the new individual’s place in it open.

The match between `I18471.AG` and `I18478.AG` also passed the numerical
checks. The published tables associate `I18478.AG` with two burial codes
at [Noratus on Lake Sevan](../../14_south_caucasus/lake_sevan/README.md).
The [proposed follow-up](../../STUDIES.md#proposed--queued-studies) treats
this comparison separately from the Bagheri-Tchala family.

The prespecified southeastern group comprises 27 assays with mean dates
of 2,075 or 2,026 years before 1950. No pair within the group or with any
other capture passed the primary rule. The [351 within-group pairs](outputs/focus_internal.tsv)
shared at least 430,818 observed markers each on the original map.
Of 388,773 historical comparisons, 372,577 had sufficient overlap. The
sole primary lead, `I15866.AG.TW` with `syr013.SG`, had no four-way interval.
Both genetic kinship fits favored the unrelated model. Sensitivity to
distant kinship remains unknown.

## How reliable are the dates?

[Akbari et al., Supplementary Table 1](https://doi.org/10.1038/s41586-026-10358-1)
gives a mean in years before 1950 for each capture. It supplies no interval
or dating method for that mean. The [same-assay comparison](outputs/date_controls.tsv)
uses 35 exact genetic identifiers with zero mismatches at jointly observed
markers. Their Akbari means fall outside the intervals in
[Carrión et al., Table S1A](https://doi.org/10.1016/j.cell.2026.09.052)
in 10 cases, including two with laboratory codes for radiocarbon dates.
Five means differ from the Carrión midpoint by more than 100 years.
For `I29525.TW`, the 387,100 joint calls agree, yet the Akbari mean converts
to 150 CE and the Carrión interval is 650–800 CE. All 35 assays come from
the Iberian panel. This check establishes that discrepancies occur, leaving
their frequency in other regions unknown.

Among the 32 stronger historical comparisons, the [recorded methods](outputs/date_review.tsv)
describe individual dates in 10 cases, dates based on relatives in three,
and contextual dates in 19. For `I43046.TW` the reference flag says direct,
but the method describes dates from the site. Its selected peers also
include no one from the listed country, Palau. That comparison requires
both provenance and population checks. Neither date agreement nor a large
difference resolved any relationship.

## Evidence and reproduction

The [joint](outputs/joint_leads.tsv), [internal shared-map](outputs/common_leads.tsv)
and [internal original-map](outputs/native_leads.tsv) lists use observed
calls only. The [design](DESIGN.md) specifies overlap, mismatch, score and
review thresholds. All leads from the separate transversion fits also
passed the primary rule. The joint fit recovered all [861 parent–child and 500 sibling
controls](outputs/controls.tsv) with sufficient overlap. Fifteen more were
sparse and eight were excluded. Both internal runs recovered the same
previously recorded sibling pair through its capture identifiers.
These controls establish detection in a selected close-kin sample.

After the ranked follow-up, the analysis expanded to cover all 32 stronger
historical leads in the joint fit and all 46 internal threshold changes
in every fit. This yielded 188 tests of 96 distinct pairs.
A [numerical pass](outputs/validation.tsv) requires a [four-way interval](outputs/tracts.tsv)
of at least 12 centimorgans in both directions on all markers and on
transversions, concordance in at least five of six substitution
classes and no comparison as strong among 135 peer comparisons on each
marker set. The same non-null transversion model must win when each of the
22 autosomes is omitted in turn. The model labels describe a limited pairwise
comparison. They do not establish relationship degrees. Both selected
parent–child controls passed this check. The two selected sibling pairs
had qualifying segments but changed their best model on chromosome omission.
A failed check therefore leaves room for real kinship.

The [peer origins](outputs/peer_audit.tsv)
show where broad or missing local comparisons limit interpretation.
These tests reuse observations. Local population structure, repeated
specimens, damage, source dates and published pedigrees still need review
before any site or family assignment. No registry links were added.

Run `python3 -BS verify.py` here to check the compact tables and their hashes.
To rebuild, use the [intake environment](../README.md#reproduction) with the
same [inputs](outputs/inputs.tsv), Discovery source and verified registry
bundle. Set `CAPTURE` to the imported capture panel and `INPUTS` to the
directory with the original genotype file and map. Set `CARRION` to the
Carrión supplementary workbook `mmc3.xlsx`. Run `bash reproduce.sh work/rebuild`
with a fresh destination. The measured runs used `COUNT_BACKEND=rocm`.
The [CPU checks](outputs/counter_checks.tsv) agreed in all 256 sampled cells
per chromosome and marker set in every fit. All 6,645,028,368 shared call
slots agreed across the internal maps. Full matrices and score arrays stay
outside Git. The compact results go under `work/rebuild/results/`.
