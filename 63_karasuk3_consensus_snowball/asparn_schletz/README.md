# Does the Asparn-Schletz match hold at additional positions?

**The woman from Asparn-Schletz matched the Karasuk-3 family's new
predictions more often than 25 of 45 Austrian peers. The test required
36.** Her lead over the peers averaged 1.53 percentage points across the
eight centimorgans (cM) on chromosome 1. The [original nomination](../outputs/arm_b_continuous_hits.tsv)
stands. The additional evidence leaves open whether she shared a single
inherited copy with the family throughout the interval.

![The original template placed the woman ahead of all 45 peers. At the new positions she beat 7 in the first half and 39 in the second.](figures/asparn_schletz.png)

## How the father supplied a check

The [Austrian burial record](../../59_central_europe_neolithic_ca/outputs/people.tsv)
places I25329.AG at 5250–5150 BCE by context, roughly 2,500 years before
the Karasuk-3 mother in Khakassia. The combined search using the mother
and her two sons ranked this woman first among 10,763 people at 52–60 cM.
Among the [453 combinations of parent and window](outputs/selection.tsv)
with eligible earlier search results, this interval alone passed the
family checks for both children. Those 453 combinations belong to the
Karasuk-3 search. The [whole-network inventory](../../13_parental_transmission/network_inventory/README.md)
counts families separately.

At 128 positions the mother and both sons each carried two different
alleles. Which allele had the mother passed on? At these positions the
father had two identical copies. Each son must therefore have received
the other allele from the mother, assuming accurate genotypes and
parentage. The original three-person comparison had left each of
these positions unresolved.

As a check, we hid the mother's genotype at other positions across
48–64 cM, then compared predictions with her two identical copies.
The [checks](outputs/controls.tsv) agreed at 152 of 153 positions for
one son and 155 of 158 for the other, including all 38 transversions
for each. The sons shared many of the same checks. These results
qualified the interval for testing. They also helped select it.

## How much did the additional positions tell us?

Of the 128 predictions, the woman had 111 observations. She agreed
at 33, including five of 22 transversions. For each [peer](outputs/roster.tsv)
we compared only positions observed in both people. The woman won 25
comparisons, tied three and lost 17. Her average lead on transversions
was 4.96 percentage points. Both averages were positive, but the
[decision rule](DESIGN.md) also required strictly higher agreement than
at least 80% of the peers.

| Positions on chromosome 1 | Agreements | Transversion agreements | Peers beaten | Mean difference |
|---|---:|---:|---:|---:|
| Earlier template, 52–60 cM | 2,008 / 2,119 | 482 / 496 | 45 / 45 | +3.88 points |
| New predictions, 52–60 cM | 33 / 111 | 5 / 22 | 25 / 45 | +1.53 points |
| New predictions, 52 to below 56 cM | 7 / 55 | 2 / 12 | 7 / 45 | −9.04 points |
| New predictions, 56–60 cM | 26 / 56 | 3 / 10 | 39 / 45 | +12.11 points |

The earlier template row uses the same peer comparison at positions the
template could resolve. That strong agreement helped select the woman.
The two sets of positions have different allele distributions, so their
raw agreement fractions cannot measure the loss of a shared copy.

The [other comparisons](outputs/comparisons.tsv) gave the same full
interval decision with the 43 same-site peers, the 43 with the same
group label and the 60 across assays. Only two peers came from other
sites, too few to evaluate on their own. Neither adjacent flank met
the rule.

## How unusual was the second half?

We specified the halves before scoring. After seeing the split we
[defined a further check](HALVES.md) and substituted each of the 45
peers for the woman. One had only four transversions in the second half.
Among the [44 assessable substitutes](outputs/halves.tsv), 11 met the
rule on at least one half. Eight met it and equaled or exceeded the
woman's winning fraction of 39/45 on a qualifying half. Ten showed an
absolute difference between halves at least as large as her 21.15
percentage points. The split offers little basis for assigning a shorter
interval or locating an endpoint.

Over the full interval [eight of 45 substitutes](outputs/recovery.tsv)
met the rule. When we replaced each observed allele with the predicted
one with probability one half, 44,986 of 45,000 simulated comparisons
met it. This ideal case shows that the counts can reveal strong agreement.
The substitutes share peers and omit the catalogue search. Their
frequencies cannot estimate the chance of a spurious discovery in that
search.

The [Västerhus comparison](../../13_parental_transmission/vasterhus_chr14/README.md)
tests the same reasoning in a known family. The [reproduction instructions](../../13_parental_transmission/INTERVALS.md)
cover the [input hashes](outputs/inputs.tsv), [pair counts](outputs/pairs.tsv),
separate allele recount and [figure](figures/asparn_schletz.pdf).
