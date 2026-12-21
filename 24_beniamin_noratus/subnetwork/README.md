# Can a third relative recover the Beniamin connections?

**Only the Tomb 1 family consistently shows evidence of kinship across
sites when we hide the direct DNA comparison.** Tomb 19 has the stronger
direct match. Adding a third relative there gives us a more specific
chronological test. If the dates mark deaths and we allow parenthood
at 12–60 years and lifespans up to 100 years, one possible family fits
the DNA and the archive dates. It requires two early deaths and exceptional
longevity, and misses the original published dates by at least 6.5 years.

The [regional study](../../14_south_caucasus/armenia/README.md) identified
both pairs and held them for date review. In each row below, A and B
are published relatives at Noratus. C is the man from Beniamin whose
relationship to A we want to test.

| Family | A at Noratus | B at Noratus | C at Beniamin |
|---|---|---|---|
| Tomb 19 | I18467, Tomb 19 | I19323, Tomb 18 | R11536, Burial 17 |
| Tomb 1 | I18470, Tomb 1 | I19321, Tomb 1 | R11675, Burial 7 |

## What the network can see

We hid each disputed link and searched for someone with a measured
connection to both people. The [seven-person network](outputs/case.jsonl)
includes the six people above and a further man from Tomb 1, I18481.
Neither its five possible intermediaries per pair nor the 119 in the
[full Armenian network](../../14_south_caucasus/armenia/outputs/panel.jsonl)
completed either route. Each B links to A. Neither B has an accepted
link to C. The [earlier screen](../../14_south_caucasus/armenia/outputs/review.tsv)
found a local signal alone for I19323 and R11536. The comparison of
I19321 with R11675 failed the check for balanced allele sharing.

The same [search](outputs/search.tsv) found exactly one route for a
[known uncle and nephew](../STANDARDS.md) at Bagheri-Tchala. The
intermediary was the uncle's brother, the nephew's father. The identification
of the family roles comes from the published study.

The [wider search](../merged/README.md) extended this test to 830
possible intermediaries per disputed pair. Neither pair gained a path.
The separate tests below use observations from the three people in
each family.

## What the underlying DNA adds

The graph leaves out observations that fall below its threshold. We
tested whether the way B shares DNA with A and C along each chromosome
contains information about A and C. A person could be related to one
through each parent, leaving A and C unrelated in the recent family.
Alternatively, all three could have inherited copies from one ancestor.
We compared [1,379 family trees](outputs/trees.tsv) without dates or
kinship labels, then applied the dates to each whole family.

We dropped every position where only A and C could be compared. Where
all three had calls, we kept either A with B or B with C, alternating
along the genome. We then reversed the choice. No position in either
test directly compares A and C. The second marker set uses only
transversions, which are less sensitive to common ancient DNA damage.
Both tests reuse the same samples and can draw information from nearby
positions. They measure sensitivity to the choice of observations.

The table gives the [loss of fit](outputs/summary.tsv) in natural log
units when A and C must have no recent link. Larger values favor some
relationship. We retained every history within two units of the best.
This descriptive rule was set [before fitting](DESIGN.md). It supplies
neither a probability nor an error rate.

| Direct comparison hidden | All markers | Reversed split | Transversions | Reversed split on transversions |
|---|---:|---:|---:|---:|
| Tomb 19 and Burial 17 | 1.62 | 5.65 | 1.15 | 1.15 |
| Tomb 1 and Burial 7 | 9.78 | 6.74 | 2.99 | 4.50 |
| Known uncle and nephew | 46.01 | — | 60.34 | — |

The model recovered the published brothers and father–son relationship,
and hence the uncle and nephew, on both marker sets. Only the two
primary families had a reversed split. In Tomb 19, three of the four
tests admit no recent link. In Tomb 1 all four favor a link. The first
all-marker split admits only first degree within two units, even though
the complete observations place the pair at second or third degree. **Neither hidden comparison reliably
recovers the degree.** Removing both sites from the reference sample
leaves this difference between the families intact.

In each family we also substituted the other Beniamin man's DNA. Both
comparisons admitted no recent link on both marker sets. These men were
selected for their weak prior matches. They provide a check on specificity,
with no independent assurance that they were unrelated.

## When all three people can be compared directly

* **Tomb 19.** Every [near-leading tree](outputs/near.tsv) puts I18467
  and R11536 at second degree on both marker sets. The result survives
  all 22 [chromosome omissions](outputs/omissions.tsv) on each set.
  Half-siblings, grandparent and grandchild, and aunt and nephew can
  all fit closely on all markers.
* **Tomb 1.** With I19321 included, all markers favor third degree
  between I18470 and R11675 in all 22 omissions. The earlier
  [pair analysis](../README.md) split evenly between second and third.
  Transversions still allow both degrees, favoring second in 16 omissions
  and third in six. The leading all-marker tree puts I18470 three
  generations **before** R11675. The original dates put him at least
  173.5 years **later** if both ranges describe deaths. A first-cousin
  relationship fits the dates under the broad limits, at a cost of 2.70
  log units on all markers and 0.47 on transversions.
* **The seventh person.** Replacing I19321 with I18481 removes the
  hidden signal. With all three observed, both marker sets favor a
  third-degree link from I18470 to I18481 and a second-degree link from
  I18470 to R11675, with no recent link between the other two. The two
  relationships could run through different parents of I18470. I18481
  and I19321 both carry burial number 1/4, with distinct specimen codes
  P5810 and P5852. They passed the regional identity checks. I18481's
  original lead remains open.

With all three people observed, the best trees that allow **no ancestral
copy shared by all three** trail by 21.25 and 16.51 log units for Tomb 19,
and by 73.64 and 26.45 for Tomb 1, on all markers and transversions
respectively. This comparison changes the family structure as well as
which copies can be inherited. It cannot identify a particular copy.
The earlier [three-way overlaps](outputs/overlaps.tsv) cover 81
centimorgans on chromosome 11 in Tomb 19 using all markers. None
survives on transversions. For Tomb 1 the overlaps span nine chromosomes
on all markers and two on transversions, chromosomes 11 and 14.
For both families the preference for trees allowing a common copy
survives omission of chromosome 11.

## Why the man in Tomb 18 matters

The [pair calculation](../README.md) for Tomb 19 leaves one simple second-degree
possibility under the broad limits if the dates mark deaths. I18467 must
be an aunt who died very young and R11536 a nephew who lived to a great
age. Now their family must also account for I19323. His published
relationship to I18467 is second or third degree. The [initial catalogue](outputs/anchor_dates.tsv)
contains 83 trees with those two relationship constraints. None can
fit the three dates under the broad limits, whether we use the published
or archive ranges. The [best dated tree](outputs/date_leaders.tsv)
instead puts the two Noratus individuals at fourth degree.

The initial calculation limited the number of transmissions that could
vary in a tree. In an **exploratory extension** we kept the aunt and
nephew and tested [eight ways](outputs/aunt_trees.tsv) for I19323 to
be a first- or second-degree relative of one of the aunt's parents.
Three histories exceeded the original limit. One of them makes the man
in Tomb 18 the brother of a grandparent of the female in Tomb 19.
This makes him her great-uncle and a fourth-degree relative of her
nephew. The [DNA scores](outputs/aunt_comparison.tsv) for this tree
fall 0.94 and 0.36 log units below the original best fits. Removing
both sites from the reference sample leaves differences of 0.55 and
0.39 units. Several other histories also fit closely. Of these eight,
only the great-uncle tree can span all three archive intervals under
the broad death assumptions.

![Proposed family and maximum death interval between Tomb 18 and Burial 17. The archive permits an interval that falls within the 328-year limit. The published minimum is 334.5 years.](tomb19.svg)

Suppose people could have children from ages 12 through 60 and live to
100. The great-uncle could be born 48 years before his sibling. From
that sibling to the man in Burial 17 there are three generations. Even
if the great-uncle died at birth, the longest gap between deaths would
be 48 + 3 × 60 + 100 = **328 years**. Every year he lived shortens it.

* The [publications](../../14_south_caucasus/armenia/outputs/dates.tsv)
  place the end of the Tomb 18 period at 1380 BCE and the earliest
  Burial 17 date at 1045.5 BCE. Their minimum gap is 334.5 years.
  Changing the date of the person in Tomb 19 alone cannot bridge it.
  Treating the date ranges as hard limits makes a 6.5-year difference
  decisive in this calculation. The underlying dates lack that precision.
* The [archive](../../14_south_caucasus/armenia/outputs/people.tsv)
  allows Tomb 18 as late as 1350 BCE and Burial 17 as early as 1047 BCE.
  The minimum gap is 303 years. That leaves at most 25 years of life for
  I19323. The separate 203-year gap between Tomb 19 and Burial 17
  requires I18467 to die by age five and R11536 to reach 95.
  These [age limits](outputs/aunt_dates.tsv) can hold together. None
  has been established for the identified remains.

If the carbon from the Beniamin petrous bone reflects his first five
years, the archive dates still miss by 90 years and the published dates
by 101.5 years for this tree. The submitted part of the bone is unknown.
Allowing parenthood through 75 and life through 110 permits the original
death intervals, while early childhood carbon still falls short.

## What remains unresolved

We kept the DNA fixed and separately tried [all 12 assignments](outputs/date_pairs.tsv)
of two distinct Beniamin date ranges among the four people in the panel.
Under the broad death assumptions in the original catalogue, five
assignments let both families
retain a near-leading tree on each marker set. They include exchanging
the two dates and four other alternatives. The original assignment
does not pass. This test lets the two marker sets favor different trees.
No assignment yields the same near-leading Tomb 1 tree on both marker
sets, even before imposing dates. The archive revision for I18470 used
relatives and cannot independently confirm his placement. **The original
laboratory assignments stand.**

These comparisons reuse the same public DNA calls. They leave out
complex relationships between parents, particularly relevant to
I18467's long runs of homozygosity. A different family structure can
change both the genetic fit and the date bounds. Neither disputed link
has entered the regional network. The most informative independent
checks remain [ages tied to the exact skeletons, direct dates and the
sampling records](../STANDARDS.md).

[Design and exploratory extension](DESIGN.md) · [Reproduction and table guide](REPRODUCE.md) · [Study 24](../README.md)
