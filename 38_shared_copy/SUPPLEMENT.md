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

## Uncertainty about the other copy

At sites where the diploid person has two different alleles, additional
sharing between the two single-allele carriers reduced the accuracy of
confident predictions. Test whether allowing for this dependence helps.
This comparison follows inspection of both the primary and the masking
results. Leave their decisions unchanged.

In the positive triples condition on a copy A shared by all three people.
Give equal initial weight to AB/AC/AD and AB/AC/AC. Update their relative
weight with the complete detection markers, then with each prediction
marker separately. Compare full marker weight and one quarter weight for
the detection log likelihood ratio to assess sensitivity to linked sites.
With no detection evidence retain equal initial weights. At the prediction
marker integrate over each unobserved founder once. Compare both mixtures
with the independent model and, in simulation, with the imposed history
known. Additional sharing in the stress block can violate both models.

Use the same positive simulations and family windows as the masking
test, irrespective of the interval decision. For the two sparse carriers
report all simulated prediction sites and the matching hidden homozygous
parent check in simulation and families. In simulation also score all three
people together at complete prediction sites with a heterozygous first
person. Report mean squared error and the yield and accuracy at 90%
confidence, separately for both marker sets. Use the previously specified
eligibility and missingness rules for the corresponding prediction tasks.
No choice of weight will be promoted on these data. This analysis cannot
identify the shared span or distinguish which of two copies shared by
siblings came from a given parent without further information.
