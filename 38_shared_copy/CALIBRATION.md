# Frozen settings before testing

The [design](DESIGN.md) preceded scoring. The
[thresholds](outputs/thresholds.tsv) come solely from the two calibration
populations. The SHA-256 is
`5e3b6b6226b0e0341c246042498fda509e3e71ea99eb8ab1facc39b94327c674`.
The calibration contained 8,000 simulations. Each condition has 20%
common segments, split equally between one common copy with independent
other copies and a common copy with both final carriers sharing their
other copy. The latter is intentionally difficult for reconstruction.
A partial segment covers half the span, alternating sides. The stress
block covers the central fifth. The pooled frequency component in the
stress condition comes from nonpedigree JPT and TSI individuals.

Round background frequencies to the nearest percentage point, bounded
to 1–99%, for the assignment lookup only. Margins use seven decimals.
The alternative restricted to testing opposite copies in single-allele
participants drops noncommon assignments in which a diploid person joins
different people via different copies. For each pairwise score, integrate
both other people independently when applicable. The twenty single-allele
draws discard the second observed allele only for the comparison. Every
method uses the same complete positions.

For modern sibling triples, draw one allele per marker at 80% availability
in each child. Use a common random mask per child across windows and both
parental directions. In the parental controls, rotate the role retaining
both alleles among child, father and mother by ordered parental pair and
use the same 80% rule for the other two. For Västerhus, use actual daughter
observations and all available confident son sites sampled once. For the
additional parental control keep a parent diploid, the other parent
single-allele, and the daughter as observed. Neither the held-out son nor
the second parent contributes to a sibling allele prediction. Evaluate at
the second child's transmissions wherever the second parent is homozygous
and the transmitted allele is unambiguous. Report all same-labeled windows
and the passing subset separately.

A call always means both marker classes support the common assignment
over all allowed alternatives at the frozen threshold. Omission stability
is a separate diagnostic. A successful partial fit requires the two-part
alternative to beat the best constant models and identify the exact
half in both classes. The two other grid points are more than 0.5 cM
away. Report sample fractions and Wilson intervals conditional on the
finite simulation pools, along with separate population and family results.
Do not pool families across arm directions as independent tests.
