# Study 35. Can we tell full siblings from a parent and child?

**The three-state model distinguished the two relationships much more
reliably than it located stretches where siblings shared both chromosome
copies.** With one observed allele per person at each marker, the model
favored the recorded relationship for all 25 first-degree comparisons.
At the marker density of the Rumin brothers, it recovered 19.7% of the
simulated length shared on both copies. The relationship comparison
merits further testing as an optional review of first-degree pairs.
The existing discovery rules and network remain unchanged.

## Why chromosome position helps

A parent passes a child one copy of each autosomal region. Full siblings
can inherit the same copy from neither parent, one parent or both. In a
simple outbred family these three states of identity by descent (IBD0, IBD1 and IBD2)
have expected frequencies of 25%, 50% and 25%. Even in IBD2, sampling
a single allele from each sibling selects different copies half the time.

Both relationships therefore predict three quarters of the ordinary
mismatch rate across the genome. The model asks whether runs of high
and low mismatch along chromosomes support a changing number of shared
copies. It uses [Adaptive Kinship's regional background](../03_adaptive_kinship/REGIONAL.md)
and the three expected mismatch rates also used by
[KIN](https://doi.org/10.1186/s13059-023-02847-7). The single-allele
observations lack KIN's within-person read comparisons.

## The Rumin brothers

The [Viking pilot](../01_viking_age_pilot/README.md) found 17,228
overlapping markers in PCA0244 and PCA0246 from Rumin, Poland. After
spacing the markers, 12,078 remained. The sibling model led the
parent–child model by **17.07 natural log likelihood units**. The lead
remained at least 12.68 when we omitted each autosome in turn. With
3,430 transversions, the less damage-sensitive subset, the lead fell to
1.48. That falls below the 2.30 units required for strong support. Both
marker sets favored siblings in all 20 additional marker selections.

![Probabilities of two shared copies within each Rumin interval and relationship accuracy, precision and recall by marker density](figures/resolution.png)

The [diploid replay](outputs/windows.tsv) recovered the original four
tracts on chromosomes 3 and 4. We then compared probabilities inside
the two windows selected before scoring. Each value averages the
probability of **two** shared copies at 1-centimorgan (cM) intervals.

| Window on the single-allele map | Imputed diploid | All single-allele markers | Transversions |
|---|---:|---:|---:|
| Chromosome 3, 22.88–66.94 cM | 89.4% | 83.3% | 71.9% |
| Chromosome 4, 45.13–166.22 cM | 16.0% | 50.6% | 53.4% |

On chromosome 4, the diploid model favored one copy in 101 of 121 bins.
The all-marker analysis favored it in 48. Its mean probability of one
copy was 45.1%, rising to 51.3% when we reduced the assumed background
mismatch by 5%. Both windows favored the expected states above 50% in
12 of 20 additional all-marker selections and none of 20 transversion
selections. Chromosome 3 passed on all 20 selections in both panels.
We required at least 16 joint successes on each panel. **The two-window
contrast failed replication.**

Across all 44 diploid tracts, the nine labelled IBD2 had higher average
two-copy support than the 35 labelled IBD1 (48.0% versus 19.9% after
aligning the maps by physical position). The diploid analysis assigned
one label to each merged tract. Both analyses use the same people and
the diploid estimates depend on imputation. Their agreement provides
a comparison with another method. Only simulation supplies known local
inheritance in this study.

## What the controls establish

The [archive controls](outputs/pairs.tsv) come from 11 connected
families. Six of the 12 sibling pairs involve the same four people at
Salme. We also counted each family equally within each relationship.
For 23 sufficiently covered pairs we drew the same numbers of transitions
and transversions as Rumin 20 times before spacing. The repeated draws
measure sensitivity within those pairs.

| Marker selection | Sibling comparisons agreeing with archive | Parent–child comparisons agreeing with archive |
|---|---:|---:|
| Original, all markers | 12/12 | 13/13 |
| Original, transversions | 12/12 | 13/13 |
| Rumin counts, all markers | 240/240 | 219/220 |
| Rumin counts, transversions | 223/240 | 193/220 |

With equal family weights, agreement at Rumin counts was 100% and
99.6% on all markers, then 92.5% and 85.2% on transversions. At full
coverage the existing two-state likelihood contrast also ranked every
sibling pair above every parent–child pair on all markers. At Rumin
counts its mean ranking accuracy was 96.5%, compared with 98.9% for a
simple measure of variation across chromosomes and 100% for the new
model. The archive classifications can draw on the same genetic
evidence. Several lineage records also conflict with the recorded
roles. These results measure agreement with a small set of archive
labels, some drawn from the same pedigrees.

## Where the comparison breaks down

In [simulated families](outputs/calibration.tsv) at the Rumin positions,
the model favored the correct relationship in 256 of 256 cases of each
kind under the baseline assumptions. Among simulated siblings, 87.6%
of the 1 cM bins called IBD2 with at least 80% probability really were
IBD2 (approximate 95% interval 86.5–88.6%). Those calls found only
19.7% of true IBD2 length (19.0–20.4%), well below the 50% target.
With 53,856 retained markers from the densest control, recovery reached
62.8%. The dense result describes one other marker distribution.

Adding 1% independent allele errors reduced recovery at Rumin density
to 10.3%. Long runs of homozygosity in one parent caused a different
problem. In those stretches the two copies carried by that parent
agree, so even a parent and child can resemble siblings sharing both
copies. The model then favored siblings for **115 of 256 parent–child
pairs**, strongly in 72. Removing the exact affected markers corrected
114 of those 115 mistakes. Removing the same number of unaffected
markers left just 72 of 256 parent–child pairs correctly identified.
This [masking check](CHECKS.md) assumes perfect knowledge of the
affected regions. It gives a reason to test externally supplied masks.

There is a second reason to restrict the interpretation. The known
Polish library mixture favored parent–child by 5.66 log units when
forced into the two-way comparison. Independent identity, sample
quality and first-degree evidence remain essential.

Finally, a sibling model expects two shared copies across a quarter
of the map even with no observations. Summing Rumin's probabilities
gave 872.5 cM, close to that prior expectation of 874.25 cM. The pilot's
600.6 cM counted whole diploid tracts labelled IBD2. These quantities
answer different questions. The sparse observations do not establish
a new IBD2 length for the brothers.

The [registered design](DESIGN.md) defines the three decisions.
[Reproduction instructions](REPRODUCE.md) give the input provenance,
calculation and offline checks.
