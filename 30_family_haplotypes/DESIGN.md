# Study 30. Can a parent and child find a shared chromosome copy?

## Decision before reading genotypes

Test whether an explicitly oriented parent–child relationship helps find
a third person and an interval worth checking. Keep this pilot outside
the toolkit. The earlier [joint coordinate result](../29_regional_followup/README.md)
at Bagheri-Tchala motivated the experiment. It cannot serve as a blind
discovery. Keep all earlier results, identity holds, thresholds and
registry files unchanged. Use only public historical observations.

Read the nine-panel registry release
90042b3ae9d3e817741ef9403e4c7defb685eb3bba69ca3a077390c905d51943
through Genetic Network Discovery 9d142de. Take every parent_child record
and require a named parent. Report the unknown direction separately.
Use only the corresponding historical panel in Study 29, with the same
public AADR v66.p1 assays and prior quality, identity and damage rules.
Require exact membership after the recorded six archive exclusions.
Retain Study 29's 22-autosome holds, check identifiers and exclude any
additional registry holds. Keep one random allele per site. Exclude
assays with diploid heterozygous calls. Use transversions alone for
damage-restricted people and therefore exclude them from this two-set
experiment. The boy's mother I14603 has a questionable assessment and
stays outside the experiment.

For each family use every other eligible person in that panel. Score
without dates, family labels, site, sex, Y, maternal labels or previous
segments as predictors. Count a retrieval control when the registry
records a relationship to **both** relatives (recorded or parent_child).
Score every eligible target before attaching these labels. Count each
parent–child–target query and report distinct unordered triples too.
A control checks retrieval of relatives. Its shared locus and transmitted
copy are unknown. Unlabelled targets are background comparisons.

## Same markers, same review budget

Use Study 28's unique autosomal map, excluding chr6 25–35 Mb and chr8
7–13 Mb, and also mask chr17 41–47 Mb (GRCh37). Partition each chromosome
into nonoverlapping 12-centimorgan bins starting at zero. Require the
map to reach both ends. Retain only positions observed in the three
people, with at least 14 other eligible panel observations and at least
two of each allele outside the three. Estimate the alternative-allele
frequency by adding a half observation of each allele. Use at least 120
transitions for discovery and 35 transversions for checking a window.
Use counts alone to assess eligibility. Keep the check alleles out of
the ranking. Sites and windows are correlated.

At one marker let T be the allele transmitted from the parent to the
child, U the other parental allele and M the other allele of the child.
Initially draw each independently with the panel frequency. Observe
one random allele of (T,U) and one of (T,M). Sum over the possible
assignments. For a third person compare five models, with W and V
independent background alleles.

| Model | Candidate copies |
|---|---|
| Common transmission | T,W |
| Other parental copy | U,W |
| Other child copy | M,W |
| Background | V,W |
| Two separate paths | U,M |

Use the sum of natural log predictive ratios against background over
the window. The family score predicts T,W. Direct pair scores predict
a copy shared with one relative at a time, ignoring the other relative's
allele. Their predictive allele frequency is 0.75 times the panel
frequency plus 0.25 times the observed allele in that relative.
Compare the stronger pair score, weaker score and sum with the family
score on identical positions. These are ranking statistics. Linked
markers and uncertain frequencies preclude a literal likelihood
interpretation.

Keep each target's best transition window per method, breaking ties by
chromosome, start and target identifier. Review the top five distinct
targets per anchor and method. Count controls both before checking
and after requiring T,W to beat background, U,W and M,W separately on
the reserved transversions at that exact window. Report the harder U,M
alternative separately. Compare both arms with the earlier Adaptive
Kinship flags and stable windows. Do not replace the original pair screen.
Only recommend a general discovery feature if the family ranking gains
at least two distinct checked control triples over the strongest pair
rule, with gains in at least two panels and no increase in the number
of unlisted checked nominations. This small operational gate cannot
validate the false-positive rate or exact transmission.

## The selected Armenian comparison

For father I14619, son I14617 and I14601, report the unknown person's
rank in the genome-wide scan, the recorded uncle I14065's rank, and
the same scores in the preselected chromosome 18 windows 45.23–57.23
and 40.94–89.75 cM. Include both marker classes separately, leave
out each quarter of the long interval in turn, and repeat with
Bagheri-Tchala excluded from the frequency estimates. The two marker
classes were already used to choose these coordinates in Study 29.
Inspect the rank at those coordinates among the other Armenian
comparisons. Report uncertainty about the endpoints and phase.

At both windows fix the observed parent and child, frequencies and
joint marker mask. For each of the five models generate 1,000 candidate
observations per marker set with a fixed seed. Count common-copy calls
against the three simpler alternatives and against all four. Require
at least 80% sensitivity and at most 5% calls in **each** alternative
on both marker sets before even considering a specific copy assignment.
Independent sites favor resolution. These simulations test the model
under its own assumptions and cannot validate historical phase.

A position shared by three pairwise intervals can have more than one
inheritance explanation. The parent and child share a known meiosis.
Count neither the inferred allele nor a second pairwise endpoint as an
independent carrier. Report no age, migration, pedigree extension or
new network edge. Consider a dating study only after resolving copy
identity and independent branches with appropriate data.
