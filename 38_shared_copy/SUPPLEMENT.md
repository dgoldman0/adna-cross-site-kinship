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
