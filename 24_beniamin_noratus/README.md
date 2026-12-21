# Could the Beniamin and Noratus relatives have lived this far apart?

**The strongest genetic relationship presents the hardest dating problem.**
The female from Noratus Tomb 19 (I18467) and the man from Beniamin Burial 17
(R11536) consistently fit second-degree kinship in a comparison of simple
family trees. Even the closest ends of their archive dates are 203 years
apart. If both ranges date deaths, the broad age limits tested here allow
only an aunt who died as a small child and a nephew who reached at least 95.
If the Beniamin date instead reflects his early childhood, even this
arrangement falls at least 90 years short.

For the men from Noratus Tomb 1 (I18470) and Beniamin Burial 7 (R11675),
both second- and third-degree histories fit the genetic evidence. The
published dates are easier to accommodate in a third-degree history. The
archive brings the men closer in time by using information about relatives
to date I18470. That adjustment cannot independently confirm their kinship.

The [comparison with a published Armenian family](STANDARDS.md) places
the Tomb 19 pair close to an uncle and nephew in the same regional
screen. It also explains why exchanging the Beniamin dates on paper
cannot establish a sample mix-up. The [original regional study](../14_south_caucasus/armenia/README.md)
retains both pairs for date review.

We then [included one more relative from Noratus in each family](subnetwork/README.md).
With the direct comparison hidden, only the Tomb 1 family consistently
favored a relationship across sites. With the comparison restored,
Tomb 19 remained second degree. One possible tree places the male from
Tomb 18 as the great-uncle of I18467, herself an aunt of R11536. It fits
the DNA closely. Under the broad limits, the archive death dates require
the Tomb 18 relative to have died by age 25 in addition to the two age
constraints above. The original published dates exceed this tree's
maximum span by 6.5 years. The precise relationships remain open.

We then [searched the merged network](merged/README.md) with the full
Armenian panel included. Neither pair had a path through other relatives
among the 832 people. Direct tests against 704 people outside the Armenian
panel yielded no new genome-wide lead. Both disputed matches persisted
in all four reference groups. These comparisons reuse the same DNA and
leave the date questions open.

## Which dates rest on the individuals themselves?

Both Beniamin men had [direct radiocarbon measurements](outputs/beniamin.tsv).
[Antonio and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC10827293/)
used accelerator mass spectrometry on petrous bone and calibrated the results
with OxCal. The [Southern Arc study](https://doi.org/10.1126/science.abm4247)
assigned both Noratus individuals [archaeological periods](outputs/noratus.tsv).
Their ages at death are blank in Data S1.

| Person | Original publication, BCE | Archive v54.1.p1 and v62.0.p1, BCE | Archive v66.p1, BCE |
|---|---:|---:|---:|
| I18467, Tomb 19 | 1420–1250 | 1420–1250 | 1450–1250 |
| R11536, Burial 17 | 1045.5–924 | 1047–926 | 1047–926 |
| I18470, Tomb 1 | 1150–1050 | 1150–1050 | 1550–1300 |
| R11675, Burial 7 | 1490.5–1323.5 | 1492–1325 | 1492–1325 |

The two laboratory numbers and measurements remain unchanged across the
[three archive releases](outputs/versions.tsv). For I18467 the earlier
boundary changed by 30 years. The end nearest R11536 stayed at 1250 BCE.
For I18470 the entire interval changed. Among his two listed relatives,
only R11675 has a direct date. The archive gives the method without naming
the person whose date supplied the constraint. The revised interval leaves
a 150-year gap to I19321, his published relative in the same tomb.

## What the DNA favors when dates are withheld

We used the [same public genomes](../14_south_caucasus/armenia/README.md) to compare transmission of
chromosome copies under 24 simple family histories and a background model.
We fitted each pair without dates, then repeated the comparison with
transversions, a class of substitutions less sensitive to common ancient DNA
damage. The numbers below count the [22 fits obtained by leaving out one
autosome at a time](outputs/omissions.tsv) for each marker set.

| Pair | All markers | Transversions |
|---|---|---|
| I18467 and R11536 | Second degree in 22 | Second degree in 22 |
| I18470 and R11675 | Second in 11, third in 11 | Second in 20, third in 2 |
| I18470 and I18481, the earlier unlisted Tomb 1 lead | Third degree in 22 | Third degree in 22 |

Removing both sites from the reference sample or spacing markers twice as
far apart left the Tomb 19 result at second degree. For Tomb 1, removing
both sites changed the all-marker preference from second to third degree.
All 12 control pairs fell within their published ranges on both marker
sets. Several ranges include both degrees, so the controls provide limited
evidence about the ability to distinguish them. The chromosome omissions
reuse most of the same markers and measure sensitivity to individual
chromosomes.

The [two highest scores among 76 between-site pairs](outputs/cross_site.tsv)
belong to the original leads on both marker sets. The next two pair each
Beniamin man with the published Noratus relative of his strongest match.
Those comparisons fell short in the [original screen](../14_south_caucasus/armenia/outputs/review.tsv).
Coverage varies between pairs, and the family models stop at fourth degree.
This ordering alone cannot assign the two weaker pairs a degree.

## Why Tomb 19 is difficult

The DNA alone gives a slight advantage to half-siblings among the
[second-degree histories](outputs/likelihoods.tsv) in the primary analysis.
For example, on all markers the half-sibling score exceeds the aunt and
nephew score by 0.85 natural log units. The distinction between those
two relationships is much less secure than the preference for second
over third degree, a difference of 11.81 units.

First consider both dates as estimates of when the individuals died.
A grandparent has to live at least until the birth of the intervening
parent. If that parent has a child at 60 and the grandchild lives to 100,
at most 160 years can separate the deaths. Half-siblings sharing a parent
aged 12 to 60 at childbirth can be born at most 48 years apart. Their
deaths could be separated by up to 148 years.

An aunt and nephew allow a longer interval. Suppose the aunt is born
48 years before her sibling, that sibling has a son at age 60, and the
son lives to 100. If the aunt dies at birth the maximum gap is
**48 + 60 + 100 = 208 years**. Every year she lives reduces that maximum
by one year. The calculation deliberately allows both parents the same
wide reproductive span.

![The longest gaps for half-siblings, grandparent and grandchild, and full aunt or uncle with a nephew are 148, 160 and 208 years. The published gaps are 173.5 and 204.5 years.](figures/separation.svg)

The [age constraints](outputs/calendar.tsv) leave just this one
second-degree arrangement for Tomb 19. With the archive dates, I18467
must die by age five and R11536 must reach 95. With the publication dates
the 204.5-year gap tightens those limits to 3.5 and 96.5 years respectively.
The shared mother of the aunt and her sibling would have to bear children
at least 44.5 years apart in the latter calculation. These are necessary
conditions under the model. None of those ages has been established from
the two skeletons.

Allowing parenthood through age 75 and lifespans through 110 relaxes the
published limits to at most 43.5 years for the aunt and at least 66.5 for
her nephew. This extreme sensitivity check illustrates how the result
depends on biological assumptions. The reported date intervals also
have uncertainty beyond the endpoints used here.

**Could several lines of descent explain the signal?** The archive reports
about 149 centimorgans in runs of homozygosity longer than 20 centimorgans
in I18467. Such long stretches where both chromosome copies match are
associated with [related parents](https://doi.org/10.1038/s41467-021-25289-w).
We tested [six family histories](outputs/shared_ancestors.tsv) in which her
parents were first cousins. The best all-marker fit placed R11536 as her
half-brother. Transversions slightly favored her grandson. In a subsequent
[calendar check](outputs/shared_ancestor_dates.tsv), the longest separation
in the required direction among the six was 184 years under the broad
limits. Other pedigrees remain possible. The runs alone do not tell us
how her parents were related.

## Why Tomb 1 remains more open

Treating the published dates as deaths, R11675 died at least 173.5 years before
I18470. In the broad second-degree calculation, the Beniamin man must
be an uncle who died by 34.5 years and the Noratus man a nephew who
reached at least 65.5. Several third-degree relationships can also
accommodate the gap, including a great-uncle and great-nephew.

We then asked whether moving just the date assigned to the Noratus
individual could also accommodate the other published relative in each
family. In an [adult sensitivity test](outputs/calendar_summary.tsv),
we allowed deaths at 15–60 and childbirth at 15–45 years. For Tomb 1,
a date between the two original periods can satisfy both relationships.
For Tomb 19, even leaving I18467's date entirely open cannot reconcile a
second-degree connection to R11536 and a second- or third-degree connection
to I19323 of Tomb 18 within those limits. Allowing childhood deaths and
longer lives changes that result. These checks impose a shared life on
the focal person. They leave the two other people's relationship open.

## What if the radiocarbon date reflects childhood?

The [Beniamin researchers](https://pmc.ncbi.nlm.nih.gov/articles/PMC10827293/)
sent a gram of petrous bone for each radiocarbon measurement. Collagen
[near the inner ear](https://doi.org/10.1002/oa.3145) can preserve carbon
from early childhood. The public dating tables do not specify the exact
part of the bone submitted for either man. We therefore made a separate
[sensitivity calculation](outputs/petrous_dates.tsv) allowing the carbon
to date from anywhere in his life, then restricting it to birth through
age five, as in a [published cemetery model](https://www.cambridge.org/core/journals/radiocarbon/article/highprecision-bayesian-chronological-modeling-on-a-calibration-plateau-the-niedertiefenbach-gallery-grave/ABD5C7E954D1C46F035BEDFD93546219).
Both versions leave the Noratus burial periods unchanged.

**For Tomb 19 the Noratus date comes first.** At most 108 years can pass
from the aunt's death to her nephew's birth under the broad limits. To span 203 years,
the Beniamin carbon must therefore represent age 95 or later. Carbon
from his first five years allows a gap of at most 113 years. The
shortfall is 90 years using the archive dates and 91.5 years using the
published dates. Extending parenthood to 75 and lifespan to 110 still
leaves a 60-year shortfall against the archive.

**For Tomb 1 the Beniamin date comes first.** An early-life measurement
leaves time for R11675 to have children after the carbon formed. Under
the broad limits he could be I18470's grandfather or uncle. Under the
adult limits, only a great-grandfather or great-uncle fits among the
second- and third-degree possibilities using the published intervals.
The precise age represented by the dated carbon remains unknown.

## What the excavation and skeletal records add

[Nora Yengibaryan’s excavation account](https://tert.nla.am/archive/NLA%20AMSAGIR/Aramazd/2019%281%29_ocr.pdf#page=6)
describes an upper burial in Tomb 18 and two burial episodes in Tomb 21
at the cemetery near Seven Springs. A direct date from Tomb 21 places
I19328 in 904–814 BCE, at least 346 years after the archaeological
intervals assigned to two other occupants. Tomb 19 has a direct date of
1385–1131 BCE for a different individual, I19329. It cannot be transferred
to I18467. We found no specimen-level evidence establishing reuse of
Tomb 1 or Tomb 19.

[Anahit Khudaverdyan’s Table 3](https://www.academia.edu/37289682/Tumpline_Deformation_on_Skulls_from_Late_Bronze_and_Early_Iron_Age_Armenia_A_Cause_of_Enigmatic_Cranial_Superstructures_The_Mankind_Quarterly_2018_Vol_59_1_P_8_30)
lists a child aged 6–8 in burial 19/2. In the discussion she tentatively
identifies the child as a boy. The archive identifies I18467 as genetically
female and records **19(27), specimen P5778**. The two codes have no
verified correspondence.
If that child were I18467, the broad second-degree maximum would be 202
years, just one year short of the archive gap. Such a narrow difference
cannot decide the identification.

The table also lists two men aged 30–40 and 40–50 under 1/3. Two distinct
genetic specimens carry that number, I18468 (P5779) and I18470 (P5781).
Neither age can be assigned to I18470 from the number alone. If either
range applied to him, the original dates would allow a great-uncle and
great-nephew among the simple second- and third-degree models tested.
We kept these [exploratory age calculations](outputs/hypothetical_ages.tsv)
separate from the registered results.

The most useful missing evidence is a specimen register connecting P5778
and P5781 to individual skeletons, their ages and burial layers, followed
by direct radiocarbon dates on those same remains. At Beniamin the lab
sampling records could narrow the ages represented by the carbon. The Burial
17 right petrous bone dated as UCIAMS-237546 must remain distinct from
R11655, another specimen excluded for contamination. The [combined
network](../14_south_caucasus/armenia/outputs/panel.jsonl) keeps both date holds. The evidence does
not establish a direction of movement between the sites.

[Design](DESIGN.md) · [Verification and sources](REPRODUCE.md) · [Full genetic comparisons](outputs/ranks.tsv)
