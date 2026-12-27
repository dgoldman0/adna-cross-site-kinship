# Did the Karasuk-3 brothers inherit the same stretch of chromosome 2?

The [original search](../outputs/three_horizon_loci.tsv) selected the
same three people with each father–son pair at 96–104 centimorgans
(cM). Does the paternal allele that the mother helps us identify predict
their observations better than those of contemporary peers? Where
does the evidence for a common transmission change?

## Prior information and scope

This is a selected case. The original ranks, overlapping windows,
family classifications, data types and potential peer counts were
known before this design. The [medieval pair replay](../../paper2/research/06_interval_search_and_consensus_templates.md)
motivates examining the ends separately. The new comparison uses only
public ancient genomes from the Allen Ancient DNA Resource (AADR)
v66.p1, doi:10.7910/DVN/FFIDCW. A single observed allele from an
outside person can come from either chromosome. A disagreement at
one marker cannot exclude a shared copy.

Keep the original GRCh37 map and the inclusive chromosome 2 interval
73,193,440–79,859,819 bases. Split at 100 cM with ties on the right.
Include 92 to below 96 and above 104 through 108 cM as flanks. Use
fixed two-cM bins throughout for the outside comparisons and one-cM
bins for inheritance within the family. Keep the original interval
even if the evidence favors a shorter one. No other chromosome enters
the transmission test.

## Family and controls

Use the original diploid calls for father I3950.DG, mother I3388.DG
and sons I3949.DG and I6714.DG. Confirm both parental directions for
both sons and the sibling relationship in the reviewed registry
release a3e4119d. Check the digests of the three archived bundles and
their ordered markers against Study 63. Match their selected rows to
the public calls. For identity checks alone, use each family member's
single-allele shotgun record, requiring at least 99.5% agreement at
jointly called homozygous diploid sites across autosomes. Treat these
as technical replicates. Exclude duplicate Master IDs and registry
holds. Run the toolkit's 22-autosome identity audit with default
thresholds on all retained single-allele records before comparison.
Resolve any flagged pair before scoring.

* As a positive control, hide the father where the mother has two
  identical alleles and a son carries both. For each son check the
  opposite allele against homozygous calls in the father over 92–108
  cM. Require at least 100 checks and 98% agreement overall, at least
  20 and 95% on transversions. Count shared tests once in the union.
  A failed control blocks interpretation. This checks family calls,
  not the power to detect a distant relative.
* Where the father carries both alleles and the mother carries one
  twice, infer the allele he transmitted to each son. Record missing
  and impossible combinations separately. With at least 20 jointly
  interpretable transmissions, call a bin consistent with the same
  paternal copy below 5% sibling discordance, with different copies
  above 95%, and mixed otherwise. Sparser bins have no assignment.
  Show transversions separately. A change between bins can bracket
  a change in inheritance but cannot locate a crossover precisely.
* The **primary markers** require the father and both sons to carry
  both alleles, with a homozygous mother. The predicted base is the
  alternative to hers. Verify using the original scanner that neither
  father–son template specified a base there. Count each position
  once. These observations are linked to the selection markers and
  the mother informed the original window classification.

## Comparisons fixed before scoring

Use Krivyansky-9 I12687.AG, Vliněves VLI076.AG and Afanasieva Gora
I3387.SG. From the public rosters of Studies 60, 58 and 64 (Siberia)
respectively, use the same country and panel, a mean date within 400
years of the target and the group label containing Yamnaya, CordedWare
or Afanasievo respectively. Require primary representatives passing
archive review with at least half the target's autosomal marker count,
no damage-only restriction, no family annotation and no arm in the
reviewed pedigree. Omit Karasuk-3 and all focal people. Match the
assay exactly for the primary comparison. Repeat across eligible
assays and excluding the target's site as sensitivities. Record
availability in the original bundles. Show the reviewed siblings
I24088.AG.TW and RISE511.SG separately as family context only.

For each target report matches and calls. On positions observed in
both the target and each peer, subtract the peer's fraction matching
the prediction from the target's. Average the differences with equal
weight per peer. Report wins, ties and losses. Repeat using only
transversions. Require at least 20 target observations overall and
five transversions, and at least three peers with ten common calls
overall and three common transversions each. Use the same eligible
peers for both statistics. Call the target enriched on these markers
if it beats at least 80% of those peers strictly overall and the mean
difference is positive overall and on transversions. All three must
qualify to report joint enrichment. Report how many positions all
three actually cover and how often all three match. Do not multiply
the three comparisons or the two sons' rankings as independent tests.

For a sensitivity check, repeat the same rule treating each matched
peer as the target against the others. Then replace each of its
observed alleles by the predicted one with probability one half in
1,000 draws per peer (NumPy seed 6302, sorted identifiers). This
illustrates recovery if one chromosome always matches and the other
resembles a peer. It cannot calibrate the original selection or
real transmission errors. A sparse or unsuccessful result leaves
the original nominations in place.

## Limits on the ends

Show the primary counts in each half and flank. To examine local
support despite sparse primary markers, repeat the comparison at
all Mendelian-compatible positions where both sons' paternal alleles
are uniquely determined and agree. Require 50 target calls including
ten transversions, three peers with at least 25 common calls including
five transversions, and the same enrichment rule per two-cM bin.
For positions where the paternal transmissions differ, count
agreement with each son separately. Report changes between adjacent
bins and retain gaps. These larger sets reuse discovery observations.
The result describes where the excess is visible on this grid. It
cannot establish continuous sharing, a specific ancestor, a direction
of travel or an independently validated endpoint. No network export
or change to the original scoring is planned.
