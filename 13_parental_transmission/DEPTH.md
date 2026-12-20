# Supplement. Reducing the sampled father's read depth

This check was specified after the [registered tests](DESIGN.md). Those
tests reproduced the chromosome 1 counts. They found agreement at 216 of
219 positions with at least six unanimous paternal reads in the selected
interval. They also found frequent directional preferences in background
intervals and no gain in top-five recovery. The registered masks remove
whole stretches of markers. Lower read depth can also make a parent who
carries two alleles appear to carry just one. How much does that affect
the prediction?

Reverse the chromosome 1 experiment. Withhold the mother. Keep the
daughter's imputed genotypes fixed at probability 0.99 or higher. Use the
same public paternal reads, quality filters, marker eligibility, interval
and flanks. At each heterozygous daughter site with unanimous paternal
evidence, predict that her mother passed the other allele. Check against
the mother's confident homozygotes only, reporting heterozygotes and low
confidence separately. Repeat on transversions.

Use the entire sample, half, one quarter and one tenth of templates. Select
nested subsets by the first 64 bits of SHA-256 on the read name with a
fixed study prefix. Both mates stay together. Report mean retained depth
over the common marker grid, insufficient support and mixed evidence.
Use at least six agreeing reads as in the main test. Show the effect of
relaxing the minimum to one and three reads, keeping the unanimity rule.
Among checked sites report how often the full pileup actually contains
both alleles. A single observation is a stress test of an unsafe
assumption about homozygosity. The thresholds are fixed for comparison,
without any search for a favorable minimum.

These are nested views of the same observations. This tests loss of
information under direct read counting in one individual. It leaves the
daughter and the withheld mother's imputation unchanged. No new downloads,
candidate searches, imputation or changes to the registered rankings are
involved.
