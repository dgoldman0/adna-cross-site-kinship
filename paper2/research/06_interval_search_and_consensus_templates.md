# Following a shared interval to another person

**Use the combination to choose whom to examine and where to look for
the end of a match.** In a retrospective test on medieval Jewish
genomes, a pair of people often sufficed to rank a recorded third
person near the top of a short list. Simple allele counts performed
nearly as well. An important gain for research was the ability to
locate disagreements that a score for the whole interval conceals.

## What the tools contribute

The Genetic Network Discovery toolkit's `genetic-network-loci` inventory
finds people and family groups with measured segments at a given
position. For a pair with suitable diploid data, the experimental
`scan_consensus.py` identifies markers where the genotypes specify
an allele on a possible shared copy. It compares those alleles with
observations in other people and tests continuity against each member
of the pair. A separate table of modern matches can then be searched
by historical person and overlapping physical positions on the same
genome build. Keep the genetic maps separate.

Chromosome 6 illustrates the division of work. A previous modern
pair search had already recorded participants B0047 and B0168 with
an Erfurt burial, I13865.AG. The historical template from Tell Masaikh
and Tàrrega ranked I13865.AG first. Following that overlap led to a
particularly informative modern genotype. At 158 markers where the
original two modern participants each carried both alleles and phasing
suggested a shared base, B0047 had two copies of that base at all
158, including 34 transversions. Those sites are linked. The search
selected this comparison, and B0047 had contributed to the phasing
panel. Repeating the phasing without B0047 preserved the estimates at
all 18 originally disputed or unresolved positions.

This complements the [Study 70 test of inheritance](../../70_non_european_mesoscale/PHASE2.md).
Homozygous markers let a third person resolve which base is possible
under a sharing hypothesis. Where two copies differ in the other
participants, the arrangement of those bases along either chromosome
still requires evidence.

## What the replay recovered

We excluded chromosomes 4 and 6 and used 156 measured pair intervals
from the main medieval Jewish network. A more permissive network
contained seven opportunities to recover a third person across six
starting intervals, five people and five chromosomes. Neither link
to that third person appeared at the position in the main inventory.
The exploratory records supplied the comparisons after scoring.
Both networks draw on the same underlying data.

| Result among seven recorded comparisons | Whole interval | Best eight-centimorgan window |
|---|---:|---:|
| Top three under both frequency references | 6 | 7 |
| Top three by unweighted allele agreement | 6 | 6 |
| Passed continuity under both references | 0 | 1 |

Each comparison had 27 eligible people. Three random names would
recover 0.78 of the seven on average. A later check exchanged names
within cemeteries while preserving eligibility and repeated targets.
Four of 22,176 assignments recovered at least six whole-interval
comparisons. Only the observed assignment recovered all seven in
short windows. Differences in coverage, relatedness and selection
limit the exchangeability of names. These counts describe priority
for review. They cannot measure a false-positive rate for inheritance
or the chance of finding another B0047.

The most useful observation concerned the ends. At 99% imputed
genotype probability the third person contradicted the pair in
**0 of 9,392** informative marker comparisons inside the recorded
three-way intersections and **38 of 500** beyond them in the chosen
windows. At 99.9% the counts were 0 of 8,327 and 30 of 429. This
comparison was exploratory. The same imputation helped define the
reported intersections, so the observed agreement cannot establish
breakpoint accuracy independently.

## Application to the archive

Start with a historical pair whose interval has already passed review.
Search its full length and shorter windows before looking at any
third-person endpoints. Retain the simple count as a comparison.
Inspect conflicts with each member, coverage on both sides and
transversions before pursuing the modern entries. Where possible,
reserve observations outside the original discovery markers.

On chromosome 5 the shorter search recovered an Erfurt person with
a Norwich pair. Two modern pairs overlapped all three people, but
both included the same modern participant. On chromosome 14 another
nomination passed continuity with both references yet retained eight
high-probability genotype conflicts, four at transversions. These
examples illustrate why a third-person ranking can guide a search
even when the evidence for one continuous inherited copy is weak.

## Evidence record

The public `jewish-genetics` repository at `99f99ed` contains the
replay under `jewish_levantine_sharing/locus_replay/`. The initial
design is at `4cae7e9` and the secondary checks at `889ea1e`.
The input hashes in `outputs/inputs.tsv` identify the catalogue and
toolkit revision `34c6adaa`. See `outputs/comparisons.tsv`,
`outputs/relabel.tsv`, `outputs/compatibility.tsv` and
`outputs/boundaries.tsv` for retrieval and conflict counts.
The original nominations and direct allele comparison are in
`outputs/original_links.tsv` and `outputs/modern_check.tsv`.
The phasing checks are in the neighboring study
`chr6_carriers/outputs/refit_bases.tsv`. These results concern method
development. The archive's historical findings and network records
remain unchanged.
