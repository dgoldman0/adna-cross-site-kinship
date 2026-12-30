# When can observed alleles reduce donor dependence?

This exploratory check follows the chromosome 19 held-out probability results
and the primary raw comparison. The remaining three chromosomes provide a
separate check on rare-allele probabilities. The primary decision criteria
in DESIGN.md remain fixed.

Changing the reference can add the same frequency shift to every region at a
site. Within-period centering already removes exactly that contribution. To
test the remaining effects, retain the original allele draw for each called
person and use the imputed dosage fraction only to fill missing draws. Keep
all masked sites hidden. Compare this with using posterior means for everyone
on the same transversions. Check the fraction of regional orderings that change
under the donor swap and the agreement with chromosomes 1–18. Count a useful
adjustment only if it reduces reversals and improves agreement in both panels.
Repeat without each predictor chromosome. This exercise adjusts the frequency
evidence. The primary shuffle subtraction tests the linkage evidence.

Separate common markers from exclusively rare markers using the two fixed
frequency bands across the unrelated reference set. For each band compare
the direction of the centered regional frequency differences on masked sites
against actual observations with at least four people per cell. Compare the
fully imputed and observed-first regional scores. Fit a separate coefficient
for the rare-marker score in addition to common markers using the same training
folds. This lets a small group of informative alleles contribute even when
common alleles dominate the unweighted sum. Compare nearby observations as
a separate and combined predictor. Never pass the raw calls of a held-out
imputation target to these estimators.

As a marker-count check, repeatedly add exactly 1,500 targets or exactly 1,500
nearby positions to a common 3,000-target baseline. Draw without replacement
from eligible sites across the four chromosomes, using 500 paired random
partitions with seed 83123. Compare mean performance, not significance across
overlapping subsamples. These sites can differ in coverage and frequency as
well as capture status.
