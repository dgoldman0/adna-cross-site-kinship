# Supplementary check after the registered comparison

The primary scores showed lower prediction loss than the first diploid
alone. At positions where this parent has different alleles, only a small
fraction of predictions reached 90% confidence. This prompted a separate
comparison with a simple transmission rule. It has no role in the
registered decision and uses the same families.

For a homozygous parent predict the allele with certainty. For a
heterozygous parent assign probability 0.75 to the first child's observed
allele. Under shared transmission and balanced outside alleles, the child
reveals the transmitted allele half the time and a random allele the rest
of the time. The chance of agreement is therefore 0.5 + 0.5 × 0.5.
Evaluate squared probability error and hard-call agreement against the
other child's transmission. Count ties as a half success. Keep the same
markers, labels and windows. Separately inspect all accepted windows,
including the ambiguous and opposite labels, where the question becomes
prediction of the second transmission irrespective of true sharing.
Keep the two lengths and the transversion subset separate.

This contrast can distinguish improved probability estimates from simply
learning to reproduce the observed allele. It cannot establish independent
validation of a refined prediction rule on these data.

## Complementary coverage

The first checks required all contributors to have observations at a
prediction site. To measure the incremental coverage when observations
are missing, mask the diploid person completely at every prediction site
after the original interval test. In positive simulated triples use the
two sparse people alone. In sibling triples use the children alone, with
the original observation masks. Use only same-labeled windows and
evaluate also the passing subset. Retain every reserved marker in a
simulated window. In the empirical windows check only sites where the
hidden focal parent carries two identical alleles, which give an
unambiguous check without using either child's call as truth. Repeat
that ascertainment in simulation. This control cannot validate prediction
at a heterozygous hidden parent.

Compare each child alone with both together and population frequency
using the same denominator. Fall back to frequency for zero observations.
Count sites with one or both observations and how many each additional
child makes observable. Report squared probability error, the yield and
accuracy at 90% confidence and transversion replication. Different children
can share their other copy. Use the existing extra-sharing simulations to
measure the consequences of treating the other copies as independent.
This is a post hoc mechanism check on the same samples.
