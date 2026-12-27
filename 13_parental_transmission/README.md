# Can a child tell us what an unsampled parent passed on?

At Catoctin Furnace, [Harney and colleagues (2023)](https://doi.org/10.1126/science.ade4995)
used a mother and her two sons to investigate the ancestry of the boys'
unsampled father. Of 8,721 modern pedigrees linked to Family A, 83% had
their most likely connection through one of his ancestors
([Fig. 7 and discussion of table S19](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Catoctin_main_Science_2.pdf#page=9)).
That percentage describes which route the model favored. Its accuracy
requires a separate test.

We extended this approach independently in a medieval family from
[Västerhus, Sweden](https://doi.org/10.1126/sciadv.aeb8588), where both
parents were sampled. **When the child's two copies could be distinguished
and the hidden parent gave a unique check, the predicted allele agreed
at 99.5% of sites in the daughter and 99.7% in the son.** A second test
asked whether this information made a known genetic match easier to find.
At equal review budgets the family ranking recovered the same number of
intervals as the direct comparison or one fewer.

The [chromosome 14 test](vasterhus_chr14/README.md) asked whether
the father could resolve positions that both rankings had left out.
The man from Staraya Ladoga matched the predicted maternal allele at
120 of 169 observed positions where the siblings received the same
allele. Where they received different alleles in the adjoining stretch,
he matched the daughter 94 times and the son 57 times. He exceeded
all seven regional peers in both comparisons. The intervals were
already known, so this tests how well the family explains a match.

## What the hidden parent can confirm

If a daughter carries A and C while her mother carries A on both copies,
her father must have passed C, assuming the genotypes and parentage are
correct. Withhold the father, make the prediction, then look at his DNA.
Two copies of C confirm the prediction. Two copies of A contradict it.
If he carries A and C, either was available to pass on.

We did this for each child with each parent hidden in turn on chromosomes
14 and 22, the autosomes available for [all four people](outputs/identity.tsv).
The table covers sites where the child carried two different alleles and
the observed parent carried two identical ones. Each genotype used for a
prediction or a check had probability at least 0.99 in the archived imputation.

| Child | Hidden parent | Predictions | Hidden call uncertain | Hidden parent carried both alleles | Agreed / checkable |
|---|---|---:|---:|---:|---:|
| Daughter | Father | 5,406 | 19 | 3,587 | 1,791 / 1,800 |
| Son | Father | 5,132 | 21 | 3,273 | 1,832 / 1,838 |
| Daughter | Mother | 6,255 | 1,235 | 3,220 | 1,791 / 1,800 |
| Son | Mother | 6,306 | 1,238 | 3,230 | 1,832 / 1,838 |

The two directions ultimately check the same sites for each child. At those
sites both parents have confident homozygous calls. We count each check
once. Using the more frequent allele in the reference panel to predict the
father's contribution would give 830 and 844 agreements respectively.
Restricting the transmission test to transversions, a class of changes less
affected by typical ancient DNA damage, gave 334 of 336 and 342 of 344.
The [checks at other probability thresholds](outputs/validation.tsv) show
how the yield changes. For the daughter, 27 of 2,030 checks disagreed at
0.95 and three of 1,485 disagreed at 0.999.

A second child also tells us something about the parent's other copy.
Including sites where both parents passed the same allele, the daughter
identified a paternal transmission at 30,234 of 43,399 eligible positions.
Her brother added 4,041 positions. At 1,358 positions the children appeared
to have received **different** paternal alleles. Their father carried both
at 1,345 of the 1,356 positions with a confident call. For the mother,
the corresponding result was 3,925 of 3,937. These [sibling comparisons](outputs/siblings.tsv)
identify two alleles at particular positions. Their order along the two
chromosomes generally remains unresolved.

The [counts of unresolved sites](outputs/yield.tsv) matter. For example,
with the father hidden, the daughter and mother left 5,759 positions with
two possible assignments, one incompatible pair of genotypes and 7,405
positions below the confidence threshold. All four individuals share an
imputation reference, so their errors can be correlated.

## Checking the father's reads directly

[Study 1](../01_viking_age_pilot/README.md) had already identified a
15.12-centimorgan match on chromosome 1 between the daughter and a man
from Staraya Ladoga, designated VK20. The earlier comparison favored the
father at 195 of 199 distinguishing sites. To test the transmission
independently of the man's genotype, we predicted the paternal allele
using only mother and daughter and inspected the father's sequence reads.

| Region | Predictions | Fewer than six reads | Both alleles observed at sufficient depth | Agreed / unanimous | Transversions alone |
|---|---:|---:|---:|---:|---:|
| Previously identified interval | 625 | 5 | 401 | 216 / 219 | 45 / 45 |
| Flanks within 165–205 million bases | 910 | 8 | 586 | 311 / 316 | 55 / 57 |

The [read check](outputs/reads.tsv) required at least six high-quality
observations of one allele and none of the other. Agreement was high
in the flanks too. Recovering what the father passed and identifying the
stretch shared with VK20 answer different questions. The [earlier read
comparison](outputs/read_control.tsv) helps locate that stretch. The
father and VK20 appeared homozygous for opposite alleles at only 3 of
2,446 comparable positions inside and 489 of 3,338 outside.

The public index request failed. A bounded download spanning the entire
test region reproduced both of Study 1's chromosome 1 read summaries at
their original precision. [The transfer record](REPRODUCE.md#the-public-alignment)
identifies the bytes checked and the limits of that verification.

### What happens at lower coverage?

With fewer reads, a parent carrying both alleles can appear to carry just
one. In a [separate depth test](DEPTH.md) we retained progressively fewer
of the father's sequencing templates, hid the mother and predicted her
contribution from the observed father and daughter. The two regions above
are combined. The cells give agreements divided by checkable predictions.

| Mean retained reads per marker | At least six agreeing reads | At least three | At least one |
|---:|---:|---:|---:|
| 15.20 | 527 / 535 | 533 / 541 | 533 / 541 |
| 7.61 | 419 / 429 | 557 / 575 | 580 / 603 |
| 3.81 | 103 / 106 | 452 / 503 | 685 / 836 |
| 1.52 | 3 / 3 | 113 / 128 | 679 / 920 |

With a one-read minimum at the lowest depth, 237 of the 241
disagreements occurred where the full data showed both paternal alleles.
Requiring six reads left almost nothing to check. The [depth results](outputs/depth.tsv)
show the cost of treating a sparse observation as a confident genotype.
They use one nested set of read samples from one person. The daughter
and mother's imputed genotypes stayed fixed.

Removing stretches of markers while keeping genotype quality unchanged
had a different effect. Across the two children, two chromosomes and
100 [masks](outputs/thin.tsv) per fraction, the median number of checkable
positions fell from 373.5 at 50% block retention to 73.5 at 10%.
At 10%, seven of 400 transversion comparisons had no checkable sites.

## Did the family information improve the search?

We ranked VK20 among [72 historical people](outputs/candidates.tsv)
from his publication with similar marker coverage. Between 53 and 72
had enough observations per interval. The direct score used positions
where the daughter carried two identical alleles. The family score
also used the positions distinguishing her parents, taking the stronger
of the two sides for every candidate. Both scores compared the person's
observations with those of other candidates at the same positions.
The [registered comparison](DESIGN.md) used the same eligible people
for both rankings on each of 13 previously identified intervals.

| People reviewed per interval | Direct ranking recovered VK20 | Family ranking recovered VK20 |
|---:|---:|---:|
| 1 | 10 / 13 | 10 / 13 |
| 5 | 13 / 13 | 12 / 13 |
| 10 | 13 / 13 | 13 / 13 |

The family score moved VK20 from fifth to fourth on chromosome 16 and
from fourth to sixth on chromosome 15. The other [ranks](outputs/ranks.tsv)
stayed the same. These windows were selected using this very comparison,
and the direct ranking already recovered all 13 within five reviews.

The direct observations favored the previously inferred side in all 13
intervals, the father on chromosome 1 and the mother in the other 12.
Only seven passed all the checks using transversions, both halves of
the interval and omission of each quarter. The same rule favored a
side in **64 of 220 evaluable background intervals** outside the pair's
previously identified segments. Six further background intervals lacked
enough observations. These regions can contain undetected sharing, so
this fraction measures how often the pattern arose in this comparison.
It cannot establish a false-positive rate among unrelated people.

**Use the transmissions to interpret a match that already has support.**
The results give no reason to change the search ranking or add an
inferred parent as another observation. A test of automated discovery
would have to find previously withheld families and intervals, rank
comparisons within a fixed budget and confirm them independently.
This single historical family cannot establish how often that would work
against modern genomes or in populations with extensive shared ancestry.

## Reviewing a family found during network expansion

The [registry inventory](network_inventory/README.md) found 37 families
with both parents identified and at least two children. Only Karasuk-3
had passing direct diploid records for all four people in the checked
archive. Five people outside the immediate family networks had
overlapping links to two family members. No modern pair met the same
four-centimorgan overlap rule in this set of families.

The Västerhus comparison asked whether the known relative ranked higher
inside previously identified intervals. A different question arises when
several modern pairs share a stretch of DNA. Can the alleles transmitted
to a child help identify which people warrant comparison there? The
following procedure combines the parental checks above with the
[modern pair register](../12_modern_network/README.md#starting-anywhere-in-the-historical-network).
Its value for finding new relatives remains to be tested.

1. **Establish the family roles.** Use reviewed parent–child relationships.
   Infer each transmission from the child and the sampled parent, recording
   uncertainty and conflicts. A sibling can add positions and sometimes
   identify both alleles of the absent parent. Keep each prediction attached
   to its source family.
2. **Search both parental contributions.** Search the eligible historical
   and modern samples genome-wide and in predefined intervals. Keep earlier
   nominations separate from comparisons found without their coordinates.
   Retain qualified genome-wide leads even when the segment test is
   inconclusive. Report reproducible segments separately.
3. **Review all pairs covering a candidate interval.** Fix its physical
   and genetic bounds. Include adjacent windows that span the interval
   and pairs with no prior match to the family. Count people, pairs and
   locations separately. Record which people the individual screen also
   found and how many comparisons depend on one shared participant.
4. **Test whether one copy fits throughout.** A person can carry the
   matching allele on different chromosomes at successive sites. Follow
   one copy per person across the full interval, checking additional
   markers where available. Count informative sites and contradictions
   for each parental origin and check transversions separately. Compare
   the partners directly after leaving out their shared contact.
5. **Measure the gain.** Repeat the selection procedure in comparison
   groups matched for population background, assay, coverage and number
   of partners. On withheld families, compare the individual search with
   the additional pair review at the same review budget. Count independently
   supported discoveries, errors and unresolved comparisons by family and
   interval.

Record the resulting groups as leads for review. Only direct evidence
meeting the study's existing criteria can support a new network link.
An inferred parent supplies no additional sampled person or route.

[Study design](DESIGN.md) · [Depth supplement](DEPTH.md) ·
[Reproduction and input guide](REPRODUCE.md) · [Review budgets](outputs/budget.tsv)
