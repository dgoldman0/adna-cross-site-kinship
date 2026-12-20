# Study 12. How far back can a modern DNA match take us?

**Following historical relatives generated many comparisons, but the full
network gave little evidence that the original stretch of DNA travelled
farther than expected.** Of 1,916 public modern participants, 728 reached a
second historical person on at least four continuous centimorgans (cM).
Reassigning matches among comparable historical people gave 711 on average.
In 969 of 9,999 reassignments the count reached 728 or more. The estimated
upper tail of 0.0970 exceeds the registered 0.05 threshold.

The distinction matters most when asking how far *back* the search went.
After checking the Pacific matches against a local reference, four modern
participants reached a burial whose whole date range preceded the first
burial. All four leads involved **the same two people on Guam**. Neither
modern window independently qualified at the earlier burial.

[Registered design](DESIGN.md) · [Source register](outputs/inputs.tsv) ·
[Reproduction and checks](REPRODUCE.md)

## Starting anywhere in the historical network

We kept the 41,315 windows selected from modern DNA before the historical
search. Each window represents a stretch of 12 cM and a pair of modern
people who may share it. Either participant can start the search. Of the
1,916 people, 229 had no qualifying partner. They remain in the denominator.
The [direct search](outputs/direct.tsv) tested each window against all 507
historical people, including people with no known historical links.
Of 20,946,705 comparisons, [19,282,076](outputs/opportunities.tsv) had
enough observed markers in both halves. The 25,653 qualifying matches
involved 1,266 modern participants and 500 historical people.

The Pacific results depended strongly on which historical population
supplied the reference frequencies. The original screen gave 14,362
matches there. Repeating it with one reference per family and excluding
the target's family gave 696.
Only **129 matched under both models**. The local calculation also had
fewer adequately observed comparisons, 3.86 million against 4.46 million.
The sensitivity check below keeps those 129 Pacific matches alongside all
11,291 matches elsewhere. Either reference can miss real sharing. The
disagreement makes counts based on the Pacific results particularly uncertain.

## Following the same stretch

Each step must preserve positive physical overlap and at least 4 cM common
to the modern window and **every** measured historical link. The original
rule allowed equal or earlier mean burial dates. The alternative asks whether
one set of possible birth years fits the whole route, allowing relatives
who lived at the same time. Each reassignment moves all the modern matches
of one historical person together within the registered comparison groups.

| Historical starting points and date rule | Modern participants reaching a second person | Mean after reassignment | Middle 95% | Upper tail |
|---|---:|---:|---:|---:|
| Original entries, mean dates | 122 | 110.3 | 83–147 | 0.2254 |
| Original entries, compatible dates | 192 | 161.6 | 132–197 | 0.0445 |
| Full search, mean dates | 634 | 624.4 | 596–653 | 0.2667 |
| Full search, compatible dates, primary test | 728 | 711.2 | 686–736 | 0.0970 |
| Full search, at least two historical links | 498 | 500.4 | 473–527 | 0.5924 |
| Full search, wholly earlier destination | 120 | 107.8 | 89–129 | 0.1372 |
| Full search after Pacific check, compatible dates | 297 | 267.8 | 234–304 | 0.0623 |
| Full search after Pacific check, at least two historical links | 57 | 53.7 | 37–72 | 0.3752 |
| Full search after Pacific check, wholly earlier destination | 4 | 1.7 | 0–6 | 0.2288 |

The [paired comparisons](outputs/continuity.tsv) show why extra opportunities
matter. Allowing contemporaries added 94 participants in the full search,
against an expected 86.7. The original medieval search gained 70 against
51.3 expected (upper tail 0.0539 for the gain). Opening all historical
starting points at compatible dates added 536 against 549.5 expected.

Of the 728 participants, 704 reached someone absent from all their direct
matches. With the Pacific sensitivity check, this fell to 263 of 297.
All 120 participants who reached a wholly earlier burial in the full search
did so through Pacific links. The four who still did so after the local
reference check came from two modern pairs on chromosomes
2 and 19. The [path records](outputs/continuations.tsv) link the Guam
burials I24527 (1402–1439 CE) and I24525 (1305–1400 CE). Both windows
also admit a route through another relative. The burial dates leave the
people's lifetimes free to overlap.

A stricter question is whether both historical people directly matched the
same modern pair on the same window. This occurred for 225 participants
against 162.0 expected. After the Pacific check, **23 remained against 3.3
expected** (upper tail 0.0002). Those 23 came from the exploratory Bray
sample and represented 16 modern pairs on nine windows. All seven historical
pairs were already in the Erfurt–Tàrrega network. Every surviving example
spanned one historical link. None reached a wholly earlier burial. This
secondary result supports local overlap while leaving the inherited
chromosome copy unresolved.

## Finding people through relatives

The [updated search](outputs/routes.tsv) uses 180 pairs with measured DNA
intervals and 54 further connections from the family records, including
screening leads. It found 483 additional historical pairs within two
intermediaries. All 1,134 shortest paths across the 717 direct and indirect
pairs admitted a joint assignment of dates. Two shortest paths had no
intermediary in common for 158 of the indirect pairs. Members of the same
family can still contribute to both paths.

For each modern participant we excluded every historical person they
already matched directly. We counted each additional person once at the
first depth that reached them. This search allows different stretches
of DNA on successive links.

| Maximum historical steps after entry | Comparisons added at this step | Total extra comparisons | Comparisons reaching a wholly earlier target |
|---|---:|---:|---:|
| One | 17,210 | 17,210 | 172 |
| Two | 11,118 | 28,328 | 308 |
| Three | 4,608 | 32,936 | 790 |

The 32,936 [comparisons](outputs/reach.tsv) involved 1,010 participants
and 146 historical targets. Of these comparisons, 12,253 had two shortest
routes from a common origin with no intermediary in common. Matched reassignment
produced [33,353 comparisons on average](outputs/reach_calibration.tsv).
The counts describe the work a wider search would propose. They supply
no estimate of the number of true relatives.

## Does a family supply additional evidence?

We used [27 groups of recorded relatives](outputs/families.tsv), keeping
six historically studied pairs as a separate reference. In the full
search 384 participants still matched a member of a recorded family
after we removed the strongest person and all their matches. The
[matched average](outputs/family_calibration.tsv) was 389.6. With the
Pacific check, the comparison became 158 against 123.8.

Most of that apparent excess came from outside the Pacific. We therefore
added an exploratory [same-site check](outputs/site_check.tsv) for those
13 families. Of 42 family members, 36 had an eligible substitute at their
own site. The choice of comparison group changed the interpretation.

| Participants matching relatives outside the Pacific | Observed | Expected with country matching | Expected with site matching | Same-site upper tail |
|---|---:|---:|---:|---:|
| Still matched after removing the strongest person | 157 | 123.0 | 149.8 | 0.2151 |
| Remaining match on a different chromosome | 138 | 114.3 | 135.9 | 0.4190 |
| Same modern pair and window matched two relatives | 97 | 51.0 | 82.7 | 0.0216 |

The last result depended appreciably on one Hungarian group. Leaving out
the four people from Kunszállás and Kunpeszér reduced the [observed
count](outputs/influence.tsv) from 97 to 71. Repeated windows and shared
population backgrounds limit how independently these families can be assessed.

## Can a modern match suggest a bridge?

After the Pacific check, [56 modern pair comparisons](outputs/shared.tsv)
across 51 windows reached both a Pacific burial and a burial elsewhere.
Exchanging the matching pairs within the same window and modern array
combination gave [26.8 on average](outputs/exchange.tsv). The 56 starts
yielded 166 distinct historical pair–window comparisons. Of 165 with
enough [markers absent from both modern arrays](outputs/markers.tsv), 48
passed the additional historical test.

In an exploratory follow-up, we kept the number of shared starts fixed in
each window and array combination. We reassigned which positive starts
coincided, carrying all the historical matches of each start together.
At least one historical pair passed the additional test for **24 of the
56 starts**, against [15.4 expected](outputs/bridge_check.tsv). Only 33
starts were in groups whose count varied across draws. The extra markers
can be correlated with those used for selection. The same broad frequency
reference produced very high pass rates across disconnected Pacific groups.
Together with the sensitivity to that reference and the many secondary
comparisons, this limits the result to a lead for testing specificity.

Only the full 4 cM comparison with compatible dates was the primary test.
The study establishes no new historical kinship, individual ancestry or
migration. The source networks and their existing genome-wide leads are
unchanged.
