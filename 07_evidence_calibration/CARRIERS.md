# A separate test for a known stretch of inherited DNA

Suppose we know the sequence of a short inherited stretch and want to find someone else carrying it. Can one numerical cutoff give sparse and dense data a fair chance at the same search-wide error limit? A carrier can be a distant relative. This experiment tests one specified interval at a time and supplies no pedigree labels to the [kinship study](DESIGN.md).

## A paired search

Use the public donor source and recording rules in the main protocol with a separate random stream. Before making the three partitions, reserve 32 unrelated people per source group to estimate allele frequencies. Within each partition draw 112 distinct candidates and a separate target donor from the same group. Use the European group for the primary comparison. Apply the frozen decision rules to 200 additional evaluation searches in the African group, using that group's frequency reference. Select one phased target chromosome and a 3-centimorgan interval uniformly by genetic length over valid autosomal starts. Freeze the target before inspecting candidate scores. Hold its sequence fixed and fully known in every comparison. This deliberately removes uncertainty in reconstructing the original carrier.

Make a negative search with the 112 unaltered candidates. In a matched copy, insert the exact target interval on one chromosome of one randomly chosen candidate. Keep the other chromosome, people and flanking genotypes unchanged. The endpoint is recovery of that insertion. Background matches can occur by chance or through earlier ancestry. Count them as competing matches and report exact pre-existing copies separately.

Cross two marker panels (all aligned sites and a fixed 10% subset by seeded marker hash) with two observations (one randomly sampled allele per site and both alleles without phase). Use the same site and allele draws in all applicable copies. Both observations receive the controlled errors below. Real imputation accuracy, actual array designs and damage remain unmeasured. Report marker counts, transversions, gap lengths and searches with no usable markers. Repeat on transversions alone as a diagnostic with its own null calibration. Never apply the scanner’s 12-centimorgan minimum to this 3-centimorgan target.

## What the score means

For each site let `p` be the frequency of the target allele estimated from a separate, frozen training reference with one pseudocount per allele. Sum the log ratios of the probabilities of the observed target-allele count under two models. In the background model each allele matches with probability `b = 0.01 + 0.98p`. In the carrier model one chromosome matches with probability 0.99 and the other with probability `b`. For a single observation average over the two possible chromosomes. Apply the same independent 1% allele flip to simulated observations in both searches, sharing the error draws across copies. The score orders candidates. Linkage between sites makes an empirical calibration necessary.

## Compare two cutoffs

Use 199 training searches, 199 cutoff searches and 200 evaluation searches with separate donor pools as in the main protocol. Reserve the frequency reference before partitioning. Check that each pool has enough distinct donors before starting. Include every candidate and all four observation conditions in one search. Give an empty observation a score of negative infinity. Count a missed insertion in the full denominator.

1. For a common cutoff, take the maximum raw score across the entire negative search.
2. For condition-specific cutoffs, first rank each candidate score against the 199 training negative **maxima for that condition**. Use the fraction strictly below the score. Take the maximum of those ranks across the entire negative search.

For each rule require a score or rank strictly above the 190th smallest maximum from the 199 cutoff searches. Freeze both rules. On the held-out searches report the probability of any spurious match, the number of matches per search, recovery of the insertion by condition, and how often it ranks first. Report ties and any saturation of the empirical ranks. Give paired uncertainty across complete searches. Measure the loss from sparse markers at fixed observation type and from observing one allele at fixed marker set. Keep negative and insertion copies together. A rule that raises recovery by exceeding the error limit has yet to demonstrate a gain at equal risk.

This extension has its own implementation and cost estimate pending. Its results will apply to a known target, the simulated errors and the registered search size.
