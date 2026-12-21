# Can a third relative recover the disputed Armenian links?

## Scope before fitting

Start with the [case review](../STANDARDS.md) at `11caec8`.
This is a follow-up on selected families. The pair scores, alternative
dates, the third and fourth ranks of the weaker comparisons between sites
and intersections of previously estimated segments are known. The
all-marker pair intervals overlap on chromosome 11 for both trios, and
on eight other chromosomes for Tomb 1. These observations motivate the
tests. They cannot constitute replication.

Use the following order for joint inheritance. A and C are the people
whose relationship will be hidden. B is the potential intermediary.

| Comparison | A | B | C | Purpose |
|---|---|---|---|---|
| Tomb 19 | I18467 | I19323 | R11536 | Primary |
| Tomb 1 | I18470 | I19321 | R11675 | Primary |
| Tomb 1 alternative | I18470 | I18481 | R11675 | Earlier unlisted lead in place of B |
| Bagheri-Tchala | I14065 | I14619 | I14617 | Published brothers A and B, father B and son C |
| Other Beniamin man at Tomb 19 | I18467 | I19323 | R11675 | Specificity check |
| Other Beniamin man at Tomb 1 | I18470 | I19321 | R11536 | Specificity check |

The last two use the opposite man's **DNA**, distinct from exchanging
dates later. They had weak endpoint scores in the original screen. They
are selected contrasts, not proven unrelated controls. The reference
family predicts an uncle and nephew without using the endpoint label.
No additional person enters the primary trios. I18481 is a separate
test, since his relationship remains unconfirmed. Exclude the contaminated
specimen R11655 throughout.

## Two kinds of withholding

1. Query the pinned Discovery intermediary search on the original
   [121-person panel](../../14_south_caucasus/armenia/outputs/panel.jsonl)
   and its restriction to the seven case individuals. Use measured
   intervals only, hide A–C, and count routes with two measured sides
   among all possible intermediaries. Preserve the date holds and
   withhold the weak B–C results from the graph. The family records
   classify the targets as holds. The measured panel already excludes
   them. A node with one arm is a request for evidence. Repeat the
   full panel query with the control. Keep these panels separate from
   any merged register.
2. Ask a different question using the public genotype calls. Omit every
   simultaneous A–C observation. Keep only positions where B and at
   least one other person have calls. At positions shared by all three,
   alternate which endpoint is visible, then reverse that choice as a
   sensitivity test for the primary trios. Thus each position is used
   once. This is a stricter test than withholding an annotation, although
   observations at nearby sites can still be correlated. The weaker
   B–C calls can contribute here without becoming graph links.

Use [the original design](../DESIGN.md), archive v66.p1, Genetic Network
Discovery at `9918977b19a82bdccd97ec60a1e3246dcb81660a` and its Genetic
Kinship likelihood. Reproduce all input hashes, roster, library checks
and 7,875 identity dispositions, stopping on any mismatch. Use one
representative per family from the 121 primary people, omitting all
tested families and the Tomb 1 exclusions of the parent study. Use
the same mapped positions, exclusions, minimum reference counts,
0.005 error probability and independent 0.05 centimorgan spacing of
all markers and transversions. Include loci shared by any two people.
Withhold dates, prior family roles, sex and graph outcomes from the
transmission scores. For each primary trio also remove both sites
from the reference. Use the same positions within each comparison
of histories. Re-extract and repeat with reversed task order.

## Family comparisons

Compare the three people jointly and with A–C hidden on both marker
sets. Include unrelated founders, one linked pair of degrees one to
four and all Discovery trio templates. Include additional outbred
trees made by joining two one-pair histories at one sampled person,
by attaching the third relative to a common ancestor of the other two,
or by allowing three lines to descend from one parent or couple.
Limit extra trees to at most eight variable transmission bits and
fourth degree on each generating arm. Keep models in which two people
are related to opposite sides of a third person's family and share no
recent ancestor. Exclude invalid parent counts and cycles. Preserve the
explicit edges, orientations and all three expected degrees. The set
cannot represent all possible pedigrees, including complex related
parents such as those considered in the earlier sensitivity test for
I18467. Profile over models within a class, without interpreting counts
of similar trees as probabilities.

Report highest log likelihoods relative to unrelated founders, numerical
ties within 0.00001 and a descriptive range within two natural log units
of the best. A withheld comparison recovers a specific degree only if
both marker sets and both splits for the primary trios support that
degree throughout the two-unit range. Report separately whether the
range excludes no recent link. Check all 22 chromosome omissions
for primary joint fits. Distinguish the preference for any A–C link
from evidence for a shared ancestral copy in all three. Compare the
joint fits with alternatives allowing no common copy. Inspect the
known overlaps as exploratory evidence, preserving negative results
on transversions. A coordinate overlap alone cannot demonstrate
inheritance of one copy.

## Calendar and interpretation

After fitting, impose dates and survival constraints on all three
people in each primary tree, including the actual shared ancestors.
Use the original published ranges and three age scenarios from Study
24. Repeat with the archive dates as a dependent comparison. In the
published comparisons test all 12 ordered assignments of the four
Beniamin intervals from [the earlier diagnostic](../outputs/date_assignments.tsv),
retaining only the published one as observed. Repeat allowing the Beniamin
carbon to represent ages zero through five. Compare the loss of genetic
fit when dates constrain a history, including the possibility that no
near-leading model fits. Do not infer a specimen swap from an improvement
after reassignment. Report compatible intervals as limits, not estimates
of the actual dates. No change to regional decisions, public records,
the shared registry or the underlying toolkit follows from this test.

## Exploratory extension after the main fits

The registered catalogue produced no fit to either set of recorded
death dates for Tomb 19 under the broad limits when A–B
retained the published second or third degree and A–C was second
degree. One may ask whether the eight-bit cap caused that result.
A subsequent calendar calculation, made before scoring any extra
histories, showed that it matters for the archive dates.

Keep all original tests and results. In a separate sensitivity check,
fix A as the full aunt of C, the only simple second-degree relationship
that could span the published gap in the broad scenario. Link B to
one of the two shared parents of A and her sibling through each of the
eight first- or second-degree relationships in the pair study. This
includes three histories beyond the cap, one of which places B as a
great-uncle of A. That history missed the published dates by 6.5 years
in a preliminary calendar calculation. The archive dates allowed it.
This is a targeted check of an explanation suggested by the data.
Other configurations of related parents or intermarriage remain open.

Apply the same identities, controls, markers, exclusions, masking,
settings and replay to the Tomb 19 calls. Check that the five repeated
trees reproduce their original values. Compare the eight trees with
the original scores on identical positions, retaining every loss or
improvement. Report projection limits and age constraints under both
sets of dates, with both interpretations of the dated carbon. Check
one date at a time with the other two fixed. Do not replace the original
catalogue, alter the two-unit convention or extend this targeted test to
unrelated questions.
