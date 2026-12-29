# Can an autosomal pattern keep its branches?

A pattern on chromosome 10 recurs across nearly nine thousand years of
dated samples. In West Eurasia, a different family of patterns takes
three distinguishable forms in a single millennium. Could one pattern
show both properties? If we learned to distinguish two variants of
the same core in one period, how far into the future would the
distinction still predict which alleles occur together?

## A long record on one chromosome

The Genetic Pattern Atlas [biographies study][bio] identified a
pattern of 13 markers spanning 0.47 centimorgans on chromosome 10.
Its estimated frequency in the West Eurasian samples set aside for
testing ranged from 1.12% to 4.75% across eight periods, from the
earliest samples through those dated from 1500 CE onward. Across the
**worldwide** test sample, the model identified 70 probable carriers.
The earliest dates to about 7075 BCE in Romania and the latest to
1812 CE in the United States.

Those dates tell us how far apart the observations lie. The model
can recognize a probable carrier from a partial match, so the dates
alone cannot tell us whether all thirteen alleles traveled together
on the same chromosome copy throughout that interval.

Of the 1,386 patterns nominated for persistence in West Eurasia,
1,092 met the study's replication rule. Each had an estimated
frequency of at least 0.5% in both an early and a medieval period
in West Eurasia, plus a worldwide span of at least 4,500 years in
the test sample. How much could the combinations change in between
and still be recognizable?

## Three combinations in the same millennium

The [earlier account](07_pattern_boundaries_and_persistence.md)
followed a six-chromosome core in the Carpathian Basin. In the
[expanded analysis][hier], three of the larger patterns containing
that core share **eleven** local constituents, one on each of
chromosomes 3, 4, 6, 7, 9, 10, 13, 16, 17, 18 and 22. The identities
of the local patterns agree at all eleven positions.

| Larger pattern | Constituents beyond the shared eleven |
|---|---|
| Twelve chromosomes | A pattern on chromosome 20 |
| Twelve chromosomes | A pattern on chromosome 21 |
| Fifteen chromosomes | Patterns on chromosomes 8, 12, 14 and 15 |

The arrangement suggests a way to classify the larger patterns. It
also shows how easily a classification can suggest a history that
the observations cannot establish. All three combinations registered
only in the first millennium CE. After adjustment for ancestry the
background model accounted for both twelve-chromosome signals, and
the analysis left the fifteen-chromosome case unresolved. The eleven
shared constituents emerged from comparing the three lists after
the study. The atlas has yet to test the eleven as a pattern in
their own right.

The wider survey illustrates the same distinction. The search
validated 156 ways to subdivide larger patterns into complementary
parts. A separate test asked whether earlier patterns had given rise
to diverging variants. It proposed branching for four entries. Two
had weak evidence and two had conflicting evidence. The four entries
represent three distinct combinations because two searches selected
the same one.

## How long would a classification remain useful?

A classification analogous to a Y-chromosome haplogroup would gain
its value from the information a shared core preserves as more
specific variants arise. The [proposed study][plan] starts with
closely linked markers. It asks whether two variants that retain the
same core can each predict hidden alleles in samples separated by at
least a millennium. Observations in the intervening period would help
distinguish persistence from reappearance. Changes in the surrounding
markers would show where each distinction ceases to hold.

For a local pattern, an argument for descent would also need
evidence that the defining alleles traveled together on the same
chromosome copy. Across chromosomes we can ask a different question.
How long does knowing which combination is present tell us more
about its other constituents than we could predict from ancestry
alone?

## Evidence record

The [biographies results][br] identify the chromosome 10 example
as `rcl_c0320066f77f841e:h1` at 21,657,502–22,748,909 base pairs.
In `archetypes_WestEurasia`, compare the eight estimates in
`era_em_held` with the worldwide `bounds_held`. The [carrier
rule][bounds] uses a posterior probability of at least 0.8. The
[persistence rule][rule] uses separate discovery and replication
thresholds.

In the [hierarchy results][hr], use `WestEurasia_PoolM_TrackB` in
`module_h1_self_nesting_dags`. Intersect the paired chromosome and
pattern identifiers in `hpat_289ae9d20de2`, `hpat_18ca330f7eb4`
and `hpat_ceda9937d8db`, in table order. Compare the intersection
with the six constituents of `hpat_45081b20fea5`. Check the periods
and adjusted calls in `active_epochs` and `pc10_label`. For the
survey counts, sum accepted splits in the discovery traces and
separately count entries with `history_call` equal to `H2`, grouped
by `history_state` and `node_id`. A shared constituent can occur in
many structures. These comparisons are exploratory and overlap.

[bio]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/d5a35f9573a4e715fba344255af483d59e561626/audits/BIOGRAPHIES.md
[br]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/d5a35f9573a4e715fba344255af483d59e561626/audits/biographies.json
[bounds]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/d5a35f9573a4e715fba344255af483d59e561626/audits/biographies.py#L492-L498
[rule]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/d5a35f9573a4e715fba344255af483d59e561626/audits/biographies.py#L1066-L1093
[hier]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/d5a35f9573a4e715fba344255af483d59e561626/audits/HIERARCHICAL.md
[hr]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/d5a35f9573a4e715fba344255af483d59e561626/audits/hierarchical.json
[plan]: https://github.com/dgoldman0/genetic-pattern-atlas/blob/22b4e6b272020d68c4c9e78d002176834b626201/audits/AUTOSOMAL_BRANCHES_DESIGN.md
