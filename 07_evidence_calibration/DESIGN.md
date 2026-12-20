# Study 7. The value of segment confirmation in kinship screening

## Decision and scope

Should a failed segment check remove a genome-wide kinship lead, lower its review priority, or carry little weight given the available markers? Estimate the extra protection against false leads and the loss of relatives separately. The primary target is a first- through third-degree relative. A claim about **where** two people share inherited DNA requires separate evidence of location.

This is a prospective protocol. The [Vienna and Falbygden counts](README.md) motivated the question. All previously inspected populations are development evidence. Leave the reserved Study 6 samples, labels, simulations and benchmark unchanged. The experiments here use fresh draws. They concern decisions after the ordinary screen. Network expansion, wider screening, pedigree assignment and changes to the scanner are outside this comparison.

## Compare decisions on identical evidence

Freeze the [regional screen](../03_adaptive_kinship/METHOD.md#automatic-marker-stability) and [route definitions](../06_kinship_benchmark/recovery/predict.py) at revision `a7cc623dbeb95ea4db7387fd0e778e711a806222`. Fit the background once per panel and observation pattern, blind to the pedigree. Give every rule the same eligible pairs, scores and segment measurements. Sites, donor labels, true degrees and results of individual investigations cannot enter a decision.

* Keep the three chromosome rotations, regional correction, chromosome multiplier one, sample and marker filters, damage restrictions and fit stability checks. Require all 22 autosomes, at least 12 primary people, at least six effective outside peers per person in each rotation on each marker set and at least 3,000 shared markers including 600 transversions.
* The ordinary trigger requires scores of at least 4.43 on all markers and 2 on transversions, with adjusted mismatch ratio at most 0.95. A genome-wide flag also requires the existing allele symmetry and identity checks. Count `adaptive_flag` as the starting set. Retain the reasons for withheld scores and rejected triggers.
* Record sequential losses at the original tract criteria, coincident support on both marker sets and recurrence of the same original 12-centimorgan window in at least 11 of 20 priority draws. Count `ordinary_stable` as the final subset. Preserve the 20 count-matched draws as a diagnostic. A pair that failed before resampling has no vote count. A technical failure requires replay or an incomplete result.

| Rule | Pairs available for review | Order within that list |
|---|---|---|
| Genome-wide | Every flag | Descending all-marker regional score |
| Mandatory | Flags with a stable segment | Same score |
| Priority | Every flag | Stable pairs first, then score within each group |
| Calibrated | Every flag except failures that meet the evidence rule below | Same score |

Break ties by ascending opaque pair key fixed before scoring. A retained flag is a lead. For every rule, publish the segment result separately. Neither a high score nor an inconclusive segment check supports a specific interval. Keep technical abstentions visible in the total number of opportunities.

## Truth and observation

Use phased public [1000 Genomes Phase 3](https://www.internationalgenome.org/category/phase-3/) founders and the [Study 6 pedigree layout](../06_kinship_benchmark/DESIGN.md#evidence-with-known-pedigrees). Use unrelated donors designated by the source. Stratify the European (EUR) and African (AFR) source groups by constituent population, then allocate donors by seeded permutation in equal thirds for training, cutoff selection and evaluation. Use only the training pool for development. If a source group has fewer than 112 distinct eligible donors per partition, record the shortfall and revise the design before scoring. No reference sample may include the tested donors. Draw without replacement within a panel. Reuse within a partition limits inference to that pool.

Each of eight independent families starts with founders A, B, C and D. A and B have two children E and F. E and C have G. F and D have H. Add 48 unrelated people. The 112 people give 6,216 unordered pairs, including 72 first-degree, 48 second-degree and eight third-degree pairs. The other 6,088 pairs have disjoint founders. They are negatives **for recent kinship under this model**. They may share older ancestry. Also generate panels of 112 unrelated people to measure errors where the search has no recent relatives to find.

Record every transmission and its parental haplotype before masking. Retain pedigree positives even if they share no continuous 12-centimorgan tract. Score a reported window separately for complete coverage by actual inherited sharing at every position. Report the fraction also carried by one uninterrupted founder haplotype. A correct relative can have an incorrectly localized segment.

1. The primary population contains four families and 24 singletons per source group. Assign 0.10× mean coverage to two random members of each family and twelve singletons, with the remaining 84 people at 0.50×. Match source and depth totals in the unrelated panel. Draw one random chromosome at each retained site with call probability `1 − exp(−coverage)`. Use unique, allele-aligned autosomal positions in the [Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) v66.p1 2M marker map. The primary simulation omits damage and genotyping errors. For the paired comparisons repeat the family panel with everyone at 0.50× using the same random numbers and chromosomes. Refit the entire screen. This comparison includes any loss of eligibility and changes in the learned background.
2. To isolate marker placement, take **all** flags with at least 100,000 shared markers in the uniform copy. Freeze the fitted background and flag. Rerun only segment measurements on 10,000 and 50,000 joint markers. Allocate exact counts by chromosome and transversion status in proportion to available counts using largest remainders. Within each stratum compare uniform sampling to retaining adjacent markers in randomly ordered 1-centimorgan blocks, truncating the last block to quota. Both masks start from the same calls. Record all new exclusions. This diagnostic cannot measure initial screen sensitivity.
3. Test transport to a single source group (eight families and 48 singletons from EUR) and a small minority (seven families and 42 singletons from EUR, one family and six singletons from AFR). Keep the same paired depths. Show within- and between-background results, including abstentions in the minority. The scanner infers its own population structure in every fit. Deployment receives no source labels.

Use the [panel schedule](panels.tsv) and seed 702607 with separate deterministic streams keyed by partition, scenario, pedigree type, replicate and operation. Use the same streams for the paired depths. Keep all copies of a family and all masks for a replicate together. Use index zero only for technical checks. Before generating data, freeze donor eligibility and partition hashes, marker alignment, sex assignments, inheritance simulator and version, recombination maps, error assumptions and stream derivation in a versioned manifest. Record public accessions, byte sizes and SHA-256 digests in `outputs/inputs.tsv`. Lock coded predictions before joining evaluation labels. Report any leakage and exclude the affected trial from validation.

## When can a failed check count against a flag?

Estimate two rates on **already flagged** training pairs in the primary mixed-depth panels. Let `p` be the fraction of relatives with stable segments and `q` the corresponding fraction of disjoint-founder pairs. A failed check multiplies the odds of kinship by `(1 − p) / (1 − q)` under that training mixture. High recovery among relatives alone says little if other flagged pairs pass just as often. The ratio describes the simulated mixture. It supplies no prior odds for an archaeological population.

Group flags by shared marker count (3,000–19,999, 20,000–99,999, at least 100,000), all-marker score (below 8 or at least 8) and minimum effective outside-peer count (below 12 or at least 12 across endpoints, rotations and marker sets). Freeze these bins before fitting. Show the rates separately by degree, transversion count, long gaps and inferred background. Use the following candidate rule for the comparison.

* Require each class to contribute at least 50 flags from at least 20 training panels in the bin. Estimate rates by pooled counts. Resample whole training panels 10,000 times. Treat an absent class or zero denominator in a draw as an unbounded failure ratio.
* Allow a failed check to remove a flag only if the lower 2.5th percentile for `p` reaches 0.80 and the upper 97.5th percentile for the failure ratio is at most 0.25. These are trial settings. Evaluate the frozen rule on independent donors. Report how often it falls back to the genome-wide decision.
* Mark inadequate support as **uncalibrated**. Mark a failure with sufficient controls but insufficient discrimination as **inconclusive**. Preserve both kinds of leads. No operator may merge bins, change thresholds or rescue a particular pair after viewing results.

## Measuring the trade-off

Use 100 primary family panels for training. Use 199 independent replicate indices for setting error cutoffs and 200 more for evaluation, each with a primary family panel and a matched unrelated panel. Use the first 20 evaluation indices for the uniform copies, placement diagnostics and two transport scenarios. The paired copies are stress tests. They supply no extra independent replicates. For the placement diagnostics, include the uniform copy of each population. Pair each masked result with the unmasked segment result and its alternative placement at the same count.

**At the original thresholds**, give the paired counts for every stage. For mandatory confirmation the main comparison is relatives lost versus false alerts prevented among the same flags. Report both counts and the loss per false alert prevented. If none were prevented, report the counts with no finite trade-off estimate. Under equal value per relative, that ratio gives the cost of a false alert, in missed relatives, needed to justify the loss. Report the review and compute costs independently.

**At equal review capacity**, take at most 25 surviving pairs per rule per panel. Fill slots down each ordered list and report empty slots. Also check the same initial 25 flags with no replacements to isolate rejection from ranking. Count true and false referrals, displaced pairs and recovery by degree. Priority and genome-wide rules have identical totals before truncation.

**At equal search-wide risk**, target at most a 5% chance of any false referral across a family panel and its matched unrelated panel together. Within each cutoff replicate and rule, take the largest regional score among all retained disjoint-founder pairs across both 112-person panels, before truncation. Use negative infinity for no such pair. Require a score strictly greater than the 190th smallest of the 199 maxima. This common procedure allows different score cutoffs. Freeze them before evaluation. Measure the realized risk across the matching paired searches and separately by panel type, with exact binomial intervals conditional on the donor pools. Report any excess. Different donor pools can invalidate nominal coverage. These cutoffs apply only to the registered search size and procedure.

Use paired differences across full evaluation indices for recovery, false alerts, and review yield, with 10,000 whole-index bootstrap resamples. Give 95% intervals and simultaneous 95% family coverage by Bonferroni adjustment for the three comparisons with genome-wide recovery at the risk limit. Report all relatives and the subsets eligible and already flagged. Break down first degree into parent–child and siblings. Include failure counts at each stage by overlap and depth. No pair-level independence assumption enters the uncertainty estimates.

**Decision.** A general change requires improved held-out recovery at the common risk limit, with the adjusted interval above zero and the upper 95% risk bound at most 5%. Require that the paired 95% lower bound on the change in sparse first-degree recovery (below 20,000 shared markers) exceed −5 percentage points. Lack of information on this subgroup leaves the decision open. A gain confined to the 25-slot lists supports review priority only. Report unresolved trade-offs and any harms in the transport panels. These simulations can nominate a rule for fresh public validation. They cannot change production defaults on their own.

## Separate test of a short inherited interval

The [carrier experiment](CARRIERS.md) holds the target interval fixed and varies the marker panel and genotype information. Its positives, false alerts and search size have separate definitions. Keep its results out of the pedigree calibration.

## Boundaries and cost

No new ancient individuals enter this registration. The earlier records retain the [original exclusions](../06_kinship_benchmark/recovery/DESIGN.md). Any later empirical validation requires a new roster and control lock before scoring. Reconcile archive Master IDs, skeletal and laboratory codes, locality, sex, mitochondrial and Y lineages and resequencing history. Quarantine ambiguous identities, mixtures and near-uniform mismatch ratios around 0.50 across the 22 autosomes. Keep one primary assay per person. Check archive family fields and source kinship tables independently. Unlisted pairs remain unresolved.

Start with one development pedigree panel and its two depths, with a **20-minute GEEKOM ceiling** after preparation. Use four workers at niceness 15 and one numerical thread per worker. Check allele orientation, pedigree counts, true intervals, repeatability, transversion replication, stage nesting and label isolation. Measure elapsed time, processor time, peak memory, temporary storage and the number of expensive segment checks.

The primary schedule requires 898 fits. The paired observations and transport tests add 100. At a hypothetical 10 seconds per fit, those 998 fits alone would take about 2 hours 46 minutes. The [earlier timing](../06_kinship_benchmark/CALIBRATION.md) used different data and worker counts. Estimate preparation, full fits, marker placement checks and the separate carrier test from measured costs before committing resources. Keep resumable work and log any deviations. No pilot result contributes to the registered comparison.
