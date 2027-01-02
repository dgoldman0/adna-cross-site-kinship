# Which earlier matches did the backward search add?

The search turned up earlier candidates for many modern participants.
Almost everyone in the historical sample already had a direct match
somewhere in the modern panel. What changed was which historical people
we could associate with a particular participant and stretch of chromosome.
Several leads persisted when we changed both the modern partners and the
markers available for comparison. Their family histories remain open.

## A result that survives leaving out each modern panel

On chromosome 4 the search led through I34375, a man in the Akbari
capture cohort, to I26624, a woman from the same study. The source
assigns them different regional codes (SE and SW) and mean dates of
396 and 3,900 years before 1950. Those labels tell us little about
where they lived. The question here concerns the stretch from
7,084,935 to 13,125,458 bases on the GRCh37 map.

Six modern pairs shared enough of this stretch to start a search.
Each matched I34375 strongly and I26624 more weakly. We could then
compare the two historical people at positions unavailable to the modern
pairs. The [six starts](outputs/repeated.tsv) involved eight modern
participants. Three pairs came from Bray, one from Gladstein–Hammer and
two paired the same Behar participant with different Gladstein–Hammer
participants.

After reviewing the repeated results, we removed all starts involving
one modern panel at a time. Of the 390 leads that met the partner and
marker checks below, 265 retained two pairs with nobody in common
without Behar, 146 without Bray and 228 without Gladstein–Hammer.
**Only the I34375–I26624 comparison retained such pairs under all
three omissions.**

The historical scores were 4.10 overall and 2.70 on transversions at
525 positions outside Behar and Bray. Removing all Gladstein–Hammer
positions left 451 observations, including 83 transversions. The scores
fell to 3.25 and 2.26, just above the thresholds of 3 and 2. None of
the [six matched substitutes](outputs/union_repeat_controls.tsv) for
I34375 produced a repeat with I26624. This exploratory comparison reuses
the same historical calls and the original allele frequencies throughout
the panel omissions. We still need to determine whether the modern pairs
and both historical people could share the same chromosome copy.

## Other comparisons on the same stretch

Nine modern pairs matched I34375 strongly enough for us to check
a weaker match to I40585, a woman whose reported mean date is
654 years earlier. At positions
that none of the modern arrays measure, the two historical people
[agreed more than expected](outputs/stability.tsv) across both halves
of the stretch. They shared observations at 557 positions, including
107 transversions. The scores were 3.73 overall and 2.77 for
transversions.

The 9 pairs involved 9 modern people. One participated in 4 pairs,
but we could still find two pairs with nobody in common. All 9 came
from Bray and used the same historical comparison. We retain the
[earlier study’s caution about the Bray panel](https://github.com/dgoldman0/jewish-genetics/blob/b93c56acee0441bc04b86715c764a56eead0c2e6/modern_placement/08_single_seed/README.md#who-gets-a-chance-to-enter)
because its calibration was exploratory.

Another comparison shows how sensitive the evidence can be. In the
same window 7 modern pairs led through I34375 to I42368. When we excluded
the Behar and Bray markers, the two historical scores were 3.22 and
2.27. After we excluded the Gladstein–Hammer markers too, 554 joint
observations remained and the scores fell to 2.75 and 1.43. I42368
therefore stays on the original list with a failed sensitivity check.

## How often did this happen?

The [2,513 public modern profiles](outputs/modern.tsv) included 1,774
Behar participants, 467 from Bray and 272 from Gladstein–Hammer.
We restored 325 Behar participants set aside for a prior pilot.
For each modern pair and interval that qualified as a start, we
screened the [9,371 Akbari captures](outputs/roster.tsv) without an
identity flag. A strong direct match supplied the
intermediate for a further comparison with an earlier person who
scored more weakly on that same start. We used observed calls from
the Akbari additions for both historical steps.

| Modern comparisons | Starts | Direct matches | New paths | Priority paths |
|---|---:|---:|---:|---:|
| Original Behar and Bray | 41,315 | 158,234 | 114,014 | 46,059 |
| With restored Behar participants, excluding Gladstein–Hammer | 7,761 | 23,957 | 15,768 | 6,424 |
| With Gladstein–Hammer participants | 35,439 | 84,966 | 48,074 | 19,616 |
| **Total** | **84,515** | **267,157** | **177,856** | **72,099** |

A new path ends below the original direct score cutoff for that start.
The [priority subset](SENSITIVITY.md) also passed both steps using
regional allele frequencies and qualified for the tighter comparison
below. The [survey totals](outputs/summary.tsv) count every path, even
when several lead to the same person.

Across all partners and intervals, [2,254 modern participants](outputs/groups.tsv)
had a qualifying start and 2,185 had a direct match. For 2,048 participants
the search added someone absent from their entire direct list. For
**1,955 participants** at least one such addition met the priority criteria.
Counting each modern participant and historical person together only once
gives [120,586 additional combinations](outputs/recurrence.tsv) beyond
489,593 direct ones. A modern pair contributes both participants to these
counts. The evidence belongs to the stretch they shared.

The distinction matters at panel scale. Direct matches already reached
9,370 of the 9,371 captures. The only extra person in the full panel,
I48191, had the fewest calls on the intake grid. The path through I44387
failed the regional historical check and fell outside the tighter
comparison. Every priority target had a direct match with someone else
or on another start.

## What does the particular intermediate contribute?

We kept each weaker target and modern start fixed and substituted people
of similar date, region, assay and coverage for the intermediate. In
the [prespecified comparison](DESIGN.md), 168,991 of 10,065,381 assessable
opportunities passed both historical score cutoffs. That is 1.68%,
against an average of 0.66% across 39 reassignments.

After seeing that result, we [matched more closely](SENSITIVITY.md)
on genetic similarity within those groups. We restricted both historical
roles to the source unrelated subset, removed damage and identity flags,
and required a reported gap of at least 250 years for every substitute.
We also excluded targets connected to any potential intermediate in
the joint kinship screen. Of 6,496,357 assessable comparisons, 101,051
passed the full historical test, including the two halves and tract
checks. The rate was **1.56% against 0.74%**. Across different regional
codes it was 1.51% against 0.72%.

![Pass rates were higher with the original match in every subset. I34375 had the most repeated leads and the most opportunities for repetition.](comparison.png)

The left panel shows the [tighter comparison](outputs/controls.tsv)
before the additional regional frequency checks. Each of the 39
reassignments produced a lower overall rate. The right panel shows the
[5,774 historical people](outputs/intermediates.tsv) who had at least
one opportunity to recur after the regional direct check. A point counts
the repeated leads through that intermediate. People can overlap on
the plot.

The [common marker check](ARRAYS.md) excluded every position measured
by any of the three arrays. Of 6,494,613 assessable comparisons,
89,909 passed, or **1.38% against 0.66%**. The advantage persisted even
though individual results changed. Substitutes need not match the
modern pair themselves. The comparison measures the value of keeping
the selected intermediate. It cannot distinguish inheritance from
population structure or local correlations among markers. The exchange
rates apply to the survey as a whole.

## Which leads warrant closer inspection?

The 72,099 priority paths involved 68,301 distinct historical pairs and
6,995 earlier people. Among them, 2,348 have reported mean dates before
500 BCE. The [repetition check](REPETITION.md) groups the paths by
historical pair and interval. Of 2,774 groups reached through multiple
starts, 2,162 had a modern participant common to every start. Only 531
had two modern pairs with nobody in common.

With the common marker exclusion, 2,452 groups recurred. Of these,
1,985 recurred under both marker choices and **390 had disjoint modern
pairs under both**. These [390 leads](outputs/stability.tsv) span 183
windows on 21 autosomes and reach 366 earlier people. The reported mean
dates place 197 of those people before 500 BCE. The windows overlap,
and the source supplies broad regional codes and mean dates. Neither
the ordering nor the apparent span establishes a route of descent.

| Intermediate | Opportunities for a repeat | Original repeats | Mean with substitutes | Repeats with disjoint partners under both marker rules |
|---|---:|---:|---:|---:|
| I34375 | 1,845 | 37 | 6.67 | 16 |
| I44285 | 177 | 19 | 1.13 | 10 |

I34375 had more than four times as many opportunities as anyone else.
His 16 persistent leads span 8 windows. Six concern the chromosome 4
interval above, including I40585 and the much earlier candidates
I42923 and I26624. Their reported mean dates are 2,550 and 3,900
years before 1950 respectively. The [tallies by intermediate](outputs/intermediates.tsv)
compare each person with every other member of their matched group
using exactly the same opportunities. We selected these examples after
seeing the results. The counts do not estimate individual probabilities.

I44285 and I35323 had the strongest [combined scores](outputs/review.tsv)
in the original ranking. Their chromosome 4 window overlaps the example
above. Six modern pairs qualified, five involving the same participant.
On the common marker set the historical scores were 5.43 overall and
5.41 for transversions. This window alone contains 32 of the 390 leads.
Before connecting the two historical pairs, we would need to check
whether they carry compatible alleles on the overlap and how often the
same pattern occurs in other people there.

## Coverage and detection limits

Of 791,990,065 possible direct tests, 729,874,056 had enough calls and
transversions on both halves. The [historical comparisons](outputs/opportunities.tsv)
included 11,750,419 earlier targets counted with their starts and
intermediates. Of these, 806,584 already met the two direct score cutoffs.
We set their 24,381 passing paths aside. Of 10,943,835 remaining tests,
3,513 lacked enough joint observations. The reported dates tied in
424,948 other comparisons, which have no assigned direction.

When we planted sharing while preserving missing calls, 113,660 of
201,900 [direct trials](outputs/direct_power.tsv) passed. Recovery
ranged from 39% in the lowest coverage class to 73% in the highest.
In the [historical test](outputs/historical_power.tsv), 65,128 of
67,003 planted comparisons passed, along with 891 unchanged comparisons.
These trials test a specific strong signal. They cannot tell us how
often a genuine distant relative would pass. A missing match carries
little weight on its own.
