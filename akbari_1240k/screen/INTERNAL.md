# Akbari-only comparison

Can a fit trained within Akbari recover additional internal pairs, and
does the extra coverage of the original capture panel change that list?
The [joint screen](DESIGN.md) already evaluates internal pairs. These
two additional fits separate the effect of the reference population from
the increase in marker density.

Include all 9,426 new capture assays in both fits, without historical
genotypes. The [within-cohort identity guard](../outputs/identity_counts.tsv)
covered all 44,420,025 pairs without a flag. The 55 holds concern historical
counterparts. Leave those captures out of the fit basis and peer pool
and mark every comparison involving them separately. The Akbari-only
basis consists of the remaining captures in Table 1’s unrelated subset
without a damage flag and with at least 20,000 observed calls including
4,000 transversions. Project the other captures onto this basis. Use
identical basis membership on both maps. The prior family classification
can be incomplete.

* Fit the same 704,968 markers as the joint screen first. Compare the
  43,903,135 common pairs directly and count the additional 516,890 pairs
  involving a hold separately.
* Fit the original 1240K map after the same chromosome 6 and 8 exclusions.
  Verify all shared calls against the imported panel. Compare the two
  internal fits on the complete set of pairs.

Use the joint screen’s rank, seeds, coverage, primary, conservative,
transversion and identity rules throughout. Refit the models and
calibration separately. Report threshold crossings in both directions,
including the southeastern subset. Agreement across these fits measures
sensitivity to the analysis choices. They reuse observations.

For a positive control, check the previously recorded sibling pair
`I22103` and `I23273` through the two master-identifier matches. Their
source assignments remain under review. This one pair cannot estimate
general sensitivity. For additional validation, prioritize up to five
primary pairs recovered by the common-grid internal fit alone relative
to the joint fit and up to five added on the original map. Use the
joint ranking and review rules for comparable pairs, with eligible
Akbari basis members as peers. Record whether the original map supports
each candidate. Keep this follow-up separate from the joint results.
