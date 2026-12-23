# Study 39. Which chromosome copy did they inherit?

**Phase helped identify which parental copy two children inherited.
It gave a smaller and less consistent advantage in deciding whether
they shared a whole segment.** In five modern families we used one
set of markers to identify five-centimorgan windows where the children
inherited the same parental copy. With both alleles observed in one
child and a single allele sampled in the other, the model chose the
transmitted allele correctly at 9,059 of 9,158 informative positions
(98.9%) held out for testing. That allele was already present in the
parent's phased data. Predicting an allele when the parent's data
were hidden was a separate, harder test.

The method met all three interval criteria in only two of twelve
registered comparisons. **Keep the method experimental.** A useful
next application would be reporting which observed copy best fits a
well-supported family transmission, with uncertain regions left open.
This study establishes neither a recovered ancestral sequence nor a
historical connection.

## What phase adds

A diploid genotype tells us which two alleles a person carries at a
marker. Phase estimates which alleles travel together along the same
chromosome. If the two estimated copies exchange order partway through
a region, following a single column can lose the inherited copy. A
genuine end to sharing can look similar.

We extended [Study 38](../38_shared_copy/README.md) to compare both
orders, allow one exchange and ask whether a competing inheritance
history fits better. A competitor could leave out any one person,
involve opposite copies, explain only a subgroup, or change within the
interval. We used the same observations twice more, once requiring the
order of a shared copy to stay fixed and once ignoring the order of the
two alleles entirely. We took the people and locations as given.

## Testing a whole interval

We used intact chromosomes from the [1000 Genomes high-coverage
panel](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
on chromosome 21. We calibrated on 9,120 simulations in two populations,
then tested 18,240 new simulations in four other populations. Each
test was repeated with a phase switch, with a shifted frequency
reference, and with both changes plus poorer coverage and more errors.
These are paired perturbations of the same 18,240 underlying trials.

Each group contained one phased person. The other people supplied
unphased diploid genotypes or a sparse observation of one allele at 80%
of markers. The table counts true full intervals recovered out of 480
in each ordinary comparison. False calls use all phased calls as the
denominator. A centimorgan (cM) measures genetic distance.

| Other people | Span | Phase retained | Phase ignored | False calls with phase |
|---|---:|---:|---:|---:|
| One diploid, one sparse | 5 cM | 412 (85.8%) | 393 (81.9%) | 17/429 (4.0%) |
| One diploid, one sparse | 10 cM | 458 (95.4%) | 429 (89.4%) | 3/461 (0.7%) |
| Two sparse | 5 cM | 356 (74.2%) | 148 (30.8%) | 19/375 (5.07%) |
| Two sparse | 10 cM | 400 (83.3%) | 382 (79.6%) | 5/405 (1.2%) |
| Two diploid, one sparse | 5 cM | 279 (58.1%) | 263 (54.8%) | 4/283 (1.4%) |
| Two diploid, one sparse | 10 cM | 428 (89.2%) | 398 (82.9%) | 4/432 (0.9%) |

![Paired recovery gains and false call fractions. The largest ordinary gain was in short intervals with two sparse people.](figures/phase.png)

The [decision rule](outputs/decision.tsv) required at least 50%
recovery, at most 5% false calls and at least ten percentage points of
improvement over ignoring phase in every ordinary and switched
comparison. Only the two switched four-person comparisons passed.
With the order artificially exchanged, requiring fixed phase recovered
7 of 2,880 shared intervals. Allowing an exchange recovered 2,279.
Ignoring phase recovered 2,013. The fixed model competed against
alternatives allowed a change, which makes it particularly vulnerable
to this perturbation.

The large 5 cM difference with two sparse people depends on calibration.
The cutoff for the unphased control was 1.5 log units and the phased
cutoff was zero. A [supplementary comparison](outputs/zero.tsv) at zero
for both reduced the gain from 43.3 to 11.9 percentage points. The
unphased false fraction rose from 3.3% to 9.4%. The phased estimate
of 5.07% narrowly missed the target, with a 95% interval of 3.27–7.78%
and a range of 2.2–8.5% across populations. Shifting the frequency
reference raised it to 6.2%. Under combined stress it reached 13.2%.

### Boundaries remain uncertain

In the ordinary trials, 49 of 52 false calls extended real sharing
past its endpoint. Among 1,440 intervals with partial sharing, the
pooled fit identified the correct side and the breakpoint within
0.5 cM in 762 (52.9%). With an additional phase exchange it did so
in 495 (34.4%). The fit permits only one change, so it cannot represent
both events separately. The phase exchange itself was easier to locate
when sharing continued throughout, with 2,239 of 2,880 within 0.5 cM.
These [diagnostic counts](outputs/scenarios.tsv) include misses.
The grid spacing was 0.625 cM or 1.25 cM, limiting endpoint precision.

## What the families could verify

The same five two-child families as Study 38 supplied a different
chromosome. We inferred which allele each child received by subtracting
the contribution of the other parent wherever that contribution was
unambiguous. Separate marker sets established inheritance labels, fit
the interval, and checked the inferred copy. The supplied phase may
already use pedigree information. These observations come from five
families, with linked sites and overlapping lengths.

When one child supplied both alleles and the other supplied a single
allele, retaining phase and ignoring it each found 27 of 33 same-copy
windows at 5 cM. They agreed on 23 and each found four the other
missed. Neither called any of the 76 opposite-copy windows. With both
children sparse, retaining phase found 21 of 33 versus 7 of 33.
At 10 cM the corresponding comparisons were 12 versus 13 and 14
versus 11 out of 14. In a separate [parental control](outputs/parent_controls.tsv)
with a phased child and both parents, the phase-aware method called
a common copy in 2/597 windows at 5 cM and 1/597 at 10 cM.

At held-out sites where the parent carried different alleles, the
model used the order inferred elsewhere to select an allele. The
98.9% agreement in the first 5 cM comparison includes all 33 labeled
windows, even the six the interval test missed. It was 99.1% on
transversions alone and 99.1% in the 27 detected windows. With an
introduced phase switch, agreement was 94.9% when the model could
change order and 57.4% when it could not. The [family breakdown](outputs/transmission_detail.tsv)
shows that most of the gain on the original phase came from three
families.

### What remains when both parental alleles are hidden?

On simulated 5 cM intervals with one diploid and one sparse contributor,
we hid the phased person at the prediction markers. We measured the
mean squared error of the predicted allele probability (Brier score,
lower is better) at sites where that person actually had different
alleles. The predictor did not know this selection.

| Other copies in the two contributors | Diploid alone | Both, assuming independence | Both, allowing extra sharing¹ |
|---|---:|---:|---:|
| Independent | 0.1378 | 0.1058 | 0.1058 |
| Shared | 0.1416 | 0.1584 | 0.1405 |

¹ The [supplementary model](SUPPLEMENT.md) knew which two people might
share a second copy. Under that favorable assumption it largely removed
the penalty for counting correlated evidence twice. In the primary test
the loss increase with extra sharing appeared in every held-out
population at both lengths and on transversions. It did not appear
with the other two group compositions.

For a family check we also had to hide the second child's genotype
and the other parent's genotype because they supplied the transmission
check. With only a sparse first child left, 1,273/1,933 predictions
made at 90% confidence or above were right (65.9%) on the informative
5 cM subset. Across all checkable sites, including identical parental
alleles, this was 16,663/17,423 (95.6%). The [difference](outputs/hidden.tsv)
shows why performance on the full set can overstate the ability to
resolve ambiguous sites. This family test cannot validate joint
reconstruction from both children at those same sites.

## Six historical challenges

We independently scored previously selected regions against
[observed Tàrrega alleles](https://doi.org/10.3390/genes17030358),
phased modern data and, where available, [unphased modern genotypes](https://pubmed.ncbi.nlm.nih.gov/25079123/).
The historical tests use the same model but have no known answer.
The windows, array densities, estimated phase and backgrounds differ
from the simulations. We applied no discovery thresholds.

On chromosome 2 the shotgun observations from burial ROQ2 disagreed
with the first estimated copy in modern sample HG01191 at 73/777
sites and with the second at 123/777. Targeted capture gave 67/771
and 124/771. The two additional modern participants change the
question. Can one copy explain all four throughout 5.05 cM?

Using merged observations and European frequencies, the pooled log
margin over the best competitor was +1.42. On the 30 transversions
it was −3.18. Even keeping assignments constant, the model in which
the three modern people shared without ROQ2 led by 1.54 log units
on those markers. Allowing a change favored sharing only to the
right of the first eighth in all nine transversion comparisons.
These are correlated sensitivity checks across three frequency
references and three library selections. They cannot locate a real
recombination event.

| Challenge | Positive margins in both marker classes on the primary interval | Effect of changing the interval |
|---|---:|---|
| Chromosome 2, HG01191 | 0/9 | Excluding the last base still gave 0/9. |
| Chromosome 1, HG01174 | 8/9 | The two burials ROQ2 and ROQ13 are related. |
| Chromosome 1, HG01070 | 1/9 | The same related pair supplied the comparison. |
| Chromosome 1, HG01311 | Pair only | There was no third participant for the joint test. |
| Chromosome 3, HG01979 | 0/9 | The later scoring window gave 9/9 and its interior 7/9. |
| Chromosome 7, HG01136 | 0/9 | Both later choices gave 8/9. |

The [sensitivity results](outputs/sensitivity.tsv) retain the earlier
and later boundaries. The later choices followed inspection of the
same candidate regions. A narrower interval may deserve investigation
even when the full interval fails. These results give no independent
confirmation of a historical haplotype or its date.

## Research decision

Prioritize testing how to distinguish a change of estimated phase
from a real end to sharing. A discriminating benchmark would permit
both events in the same interval and withhold independently phased
families and external segment calls. The present comparison supports
further research on copy choice conditional on sharing. The evidence
for automated interval discovery falls short of the registered standard.

[Design](DESIGN.md) · [Calibration](CALIBRATION.md) · [Reproduction and data guide](REPRODUCE.md)
