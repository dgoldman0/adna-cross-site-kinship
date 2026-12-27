# Does the Asparn-Schletz match extend to alleles the father resolves?

The original [Study 63 search](../outputs/arm_b_continuous_hits.tsv)
ranked I25329.AG first among 10,763 people for the Karasuk-3 mother and
both sons together on chromosome 1. Her burial at Asparn-Schletz in
Austria predates the mother's mean date by about 2,500 years. Test
whether her observed alleles agree with newly inferred maternal alleles
more often than those of comparable Austrian burials.

## Selection and prior knowledge

This is a selected lead. The family checks and observation counts were
inspected before specifying the outside comparison. Repeat the inventory
of Study 63's continuous matches in the 32-panel collection and separate
Afanasievo sample. Exclude the original hotspot and long physical span
flags by chromosome, start and parent. Collapse repeated children,
people and overlapping sources at the same eight-centimorgan window and
parent. Keep the original windows at four-centimorgan steps. Of 453
parent and window combinations only this one met the prior
[family checks](../paternal_chr2/DESIGN.md) for both children. The
outside agreement counts remain unexamined. The controls used in
selection cannot independently validate the choice.

Keep the GRCh37 interval 30,277,668–36,565,837 bases inclusive
(52–60 centimorgans, cM). Use 48–64 cM for family checks. Review
each half and the two adjacent four-cM flanks separately, assigning 56
to the right half and keeping 60 in the original interval. Never
shorten the interval to improve agreement.

## Family, observation and comparison rules

Verify public Allen Ancient DNA Resource (AADR) v66.p1 inputs
(doi:10.7910/DVN/FFIDCW), Study 63 caches, and both parental directions
and full siblings in registry release a3e4119d. Use I3388.DG (mother),
I3950.DG (father), I3949.DG and I6714.DG (sons). Check each single-allele
replicate against homozygous diploid calls across autosomes (at least
99.5% agreement). Check candidate and peer rows against the public
genotypes. Use unique master IDs, inspect skeletal and site records,
exclude registry holds and stop on unresolved 22-autosome identity flags.

Withhold the mother. At a heterozygous son and homozygous father,
check the other allele against homozygous maternal calls. Require at
least 98% agreement in 100 or more comparisons and 95% in at least
20 transversions per son and across the union. On failure retain only
diagnostic counts. For the primary predictions require heterozygosity
in mother and both sons and a homozygous father. The predicted allele
is the alternative to his. Verify that the original three-person
template left it unresolved. Count each site once. Show missing calls,
incompatible genotypes, and sibling differences separately.

Use the [Study 59 roster](../../59_central_europe_neolithic_ca/outputs/people.tsv).
Select other Austrian primary representatives in the same panel with
LBK in the group label, passing assessment, mean dates within 400 years,
at least half the target's marker count, no damage restriction, no family
annotation and no pedigree arm. The primary pool uses the same 1240k
assay. Check same-site peers alone, the exact group label, all assays
and other sites separately. Do not substitute a broader pool for a
sparse comparison.

## Decision

Apply the chromosome 2 comparison unchanged. Require at least 20 target
calls including five transversions, and three peers with at least ten
joint calls including three transversions each. For each peer, subtract
the peer's agreement fraction from the target's on the same positions.
Give each usable peer equal weight. Require strictly higher agreement
than at least 80% of usable peers and positive mean differences overall
and on transversions. Ties do not count as wins. Report halves, flanks
and alternative pools as diagnostics. Repeat on alleles specified by
the original template as a dependent comparison.

For each primary peer, omit the target and test that peer against the
others. Then model an ideal matching copy by replacing each observed
allele with the prediction independently with probability one half,
1,000 draws per usable peer in ID order, NumPy generator seed 6301.
Preserve missing calls. Report how often the rule qualifies before and
after replacement. These repeats omit the original selection, linkage
to the selection markers and potential family errors.

Success supports excess local agreement at these positions. It cannot
identify a continuous inherited copy, a particular ancestor, a migration
or an exact endpoint. A miss leaves the original nomination in the
archive. No outcome changes network links or scores.
