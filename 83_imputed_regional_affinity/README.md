# Study 83. Do imputed chromosome patterns improve regional comparisons?

**Imputation improved estimates of regional allele frequencies. We could not
show a dependable further gain from scoring short linked pairs.** At the same
4,155 common markers, recorded alleles reproduced 91 of 147 regional choices
on other chromosomes. After imputation, agreement rose to 109 or 112, depending
on which reference donors we used. Both improvements survived removing any
one test chromosome or any one sampling area.

[Explore all 147 choices and see which changed with the donors](figures/regions.html)
· [Methods and reproduction](METHODS.md) · [Study design](DESIGN.md)

## What counts as agreement

For an earlier group in Hungary, for instance, did a later group in Poland
or a later one in Italy look genetically closer? We compared the answer from
chromosomes 19–22 with the answer from 140,397 observed markers on chromosomes
1–18. Seven earlier groups and 21 pairs of later groups gave 147 comparisons.
Even the odd and even halves of the other chromosomes agreed only 119 times.
The choices share people and markers. They measure how well genetic affinities
repeat across chromosomes. We do not know which communities exchanged migrants.

We ran GLIMPSE2 on 288 ancient people from nine present-day countries, using
one observed allele per available marker and withholding a fifth of the sites
in expectation. The primary comparison used 224 people from seven European
countries, 16 people per period and country, each from a distinct family
component. The median date midpoints were 717 BCE and about 741 CE. The
remaining two countries, Georgia and Turkey, widen the range of ancestries.
In that comparison, imputation improved agreement from 263 to 283 or 278
of 324 choices at the same available markers.

## How much did the reference matter?

We kept 488 donors fixed and replaced all 312 donors from the five European
reference populations with 312 other donors. Both panels used exactly the same
ancient observations. A reversal means the panels favoured different later
groups, even if their overall agreement rates looked similar.

| Evidence on four chromosomes | With European donors | After replacement | Reversals |
|---|---:|---:|---:|
| Observed alleles at 4,155 available sites | 91 | 91 | 0 |
| Imputed frequencies at those same sites | 109 | 112 | 5 |
| Imputed frequencies at all 5,753 endpoints of common short pairs | 110 | 106 | 8 |
| Frequencies plus 44,248 short pairs | 111 | 113 | 12 |
| Short pairs alone | 87 | 94 | 35 |
| Frequencies plus pairs after subtracting the shuffled covariance | 111 | 110 | 11 |

Each entry counts choices out of 147. The [frequency and pair scores](outputs/metrics.tsv)
and [reversal counts](outputs/sensitivity.tsv) distinguish the power of the
imputed frequencies from the extra contribution of phase. The first two rows
use only sites with at least four observations per group. The full pair test
includes masked and sparsely observed endpoints.

The scoring sites match in the first two rows. The imputer can also use
observations at surrounding sites, including transitions. Restricting its
input to transversions gave [98 agreements at the 4,155 sites](outputs/features.tsv).
The comparison with 91 establishes a gain for this way of estimating
frequencies. It cannot attribute all of that gain to phase reconstruction.

With European donors, the short pairs added one agreement. They added the
same one when we first shuffled alleles among people within each group,
preserving every site's frequencies and missing calls. Without European
donors the pairs added seven, but removing Italy reversed the improvement.
The gain survived two of four chromosome omissions with European donors and
three without them. This fell short of the [criteria set before scoring](DESIGN.md).
With input restricted to transversions the gain was six, from 100 to 106.
At longer separations the result fell by one in each panel.

At the 5,753 endpoints, shuffled frequency scores alone reached 115 in both
panels. Imputation can therefore recover much of this regional ordering even when we disrupt
the original combinations within people. A single shuffle gives a useful
control but cannot establish whether shuffling usually helps.

**For population work, retain the observed comparison and check donor
sensitivity on specific links.** Subtracting covariance recovered after
shuffling reduced reversals by one and cost three agreements in the second
panel. Keeping observed alleles wherever available and imputing only gaps
cut reversals from eight to four across all common markers, but agreement
went from 110 and 106 to 107 in both panels. A more stable answer can be
less accurate. Neither correction warrants general use here.

## Rare alleles and positions outside capture targets

**Rare alleles did stand out.** At 1,035 hidden observations of a rare allele,
the mean probability assigned to that allele rose from 3.8% in the reference
to 26.8% after imputation. It reached 21.2% with the replacement panel.
Across all 71,019 hidden draws at these sites, including the much more common
major alleles, the first panel lowered mean squared error from 0.01414 to
0.01041. The [masked observations](outputs/hidden.tsv) use a pooled donor
minor frequency of 0.5% to below 5%.

At [1,198 rare sites with sufficient observed data](outputs/frequency_bands.tsv),
the raw frequencies already reproduced 101 choices. Imputation gave 99 or
96. Shuffling the input before imputation reduced those to 80 or 79. This
makes the original arrangement of rare observations worth retaining, even
though a separate score for rare linked pairs added no consistent advantage.

In an [exploratory fit](outputs/adjustment.tsv), giving common and rare
frequencies separate weights raised agreement from 110 to 114 and from 106 to
112. Reversals fell from eight to six. Omitting chromosome 20 erased both
gains, and reversals increased in every chromosome omission. Using
[observed rare frequencies alongside imputed common ones](outputs/mixed.tsv)
gave 114 and 111, with seven reversals. The small improvements need an
independent test before the weights can guide historical interpretation.

The [EPAS1 paper](../paper2/epas1/paper.tex) recovered three shared sites
outside the targeted core. They were [6, 10 and 30 base pairs from capture
targets](outputs/capture.tsv). Across the four chromosomes, adding 3,713
observed positions within 100 base pairs of targets raised agreement from
92 to 95. At [equal marker count](outputs/matched.tsv), adding 1,500 nearby
positions averaged 91.6 agreements, compared with 92.7 for 1,500 extra targets.
Against an outcome built exclusively from nearby positions on the other
chromosomes, the same-site imputation gain narrowed from 91 versus 109 or
112 in the full test to [103 versus 103 or 106](outputs/criterion.tsv).
Nearby variants can provide another check, but the available data give
little reason to treat them as a general correction for imputation bias.

## Does this carry over to the existing sequencing pipeline?

The balanced experiment reconstructed chromosomes from single observations.
Only 35.2% of evaluated genotypes in the first panel reached 99% posterior
confidence. The [archive check](outputs/archive.tsv) examined 76 original
sequencing-based imputations. Of these, 19 lacked an exact roster match, 11
more fell below the confidence threshold and 13 more shared a family component.
The 33 retained products agreed with [99.97% of 2,205,146 primary calls](outputs/archive_panel.tsv)
at confident homozygotes. That checks allele alignment. The source material
can overlap and the check says little about which variants share a chromosome copy.

Sixteen of those people formed three later groups for a
[separate comparison](outputs/archive_ranking.tsv). Using their sequencing
products and the earlier experimental imputations, frequency scores reproduced
14 of 21 choices in both panels, compared with 16 from raw observations.
Adding linked pairs gave 10 or 14. Only seven choices compared the two
European groups directly. The frequency models reproduced six, and adding
pairs gave four or five. This small check leaves the value of fully
sequencing-based imputation at both ends of a population connection unresolved.

The [timing record](runtime.tsv) covers 5,760 single-sample chromosome
imputations in just under 15 minutes with 12 workers. The
[portable verifier](verify.py) checks the design inputs, rankings,
independent regression calculations and embedded chart. These results
do not add edges to the historical network.
