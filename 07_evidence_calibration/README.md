# When should a missing DNA segment count against kinship?

A genome-wide comparison can flag two relatives even when too few markers coincide along any one chromosome to trace a shared stretch. The [adaptive scanner](../03_adaptive_kinship/METHOD.md#reading-the-automatic-result) keeps that flag. A later decision to require a reproducible segment for every lead could remove many of those relatives. **How many false leads would that decision prevent?**

Study 7 has a [prospective design](DESIGN.md) and a descriptive calculation from existing records. The new experiments have yet to run. The scanner and its defaults are unchanged.

## What a mandatory rule would have removed

We compared all ordinary genome-wide flags in the [two pooled Study 6 populations](../06_kinship_benchmark/recovery/README.md) with the subset that also had a stable segment. Stability requires the same original 12-centimorgan interval to recur in at least 11 of 20 marker selections. The comparison includes every flag, regardless of its rank.

| Population | Genome-wide flags | Stable subset | Removed | Recorded relatives removed | Other labels removed | Unlisted pairs removed |
|---|---:|---:|---:|---:|---:|---:|
| Vienna Basin | 1,018 | 726 | 292 | 276 | 8 | 8 |
| Falbygden | 79 | 64 | 15 | 13 | 2 | 0 |

The [counts](outputs/attrition.tsv) use the benchmark’s combined control definition. A pair needs an unambiguous first- through third-degree assignment from the archive or publication, with no conflicting degree. Other labels include disagreements, fractional assignments and weaker evidence. The [Swedish source audit](../06_kinship_benchmark/recovery/README.md#limits-of-the-relationship-records) limits interpretation of the combined labels. Using the archive alone, 259 of the 292 lost Vienna pairs and 13 of the 15 lost Swedish pairs have a recorded degree. These definitions overlap.

If all 276 combined Vienna records are correct, the rule could have prevented **at most 16 false leads** among those 292 removals, even if every remaining pair were unrelated. The lower bound is zero. For sites at least 10 km apart, the Vienna list fell from 20 flags to 15, losing four recorded pairs and one unlisted pair. The records cannot tell us which unlisted pairs are relatives. A search among populations with fewer close relatives could have a very different balance.

### Which first-degree relatives would survive?

Among Vienna pairs that the archive lists as first degree, the [overlap counts](outputs/first_degree.tsv) isolate the extra loss **after the genome-wide flag**.

| Markers observed in both people | Flagged | Stable among flags | Removed |
|---|---:|---:|---:|
| 3,000–19,999 | 64 | 4 | 60 |
| 20,000–99,999 | 82 | 65 | 17 |
| 100,000 or more | 140 | 140 | 0 |

Study 6 also checked every scorable pair directly. That broader search could add pairs the genome-wide screen missed. Here the same pairs enter both sides of the comparison. The apparent dependence on marker count could still reflect which families, sites and samples fall into each group.

## How to test the trade-off

The experiment will give the **same simulated relatives** different amounts and patterns of missing data. Pairs from disjoint founding families will measure false leads under the pedigree model. We will compare keeping all genome-wide flags, requiring a stable segment, using one to set review priority, and letting a failed check count against a pair only when calibration shows that failure distinguishes relatives from other flagged pairs. Each rule faces the same review limit and a separate comparison at a common search-wide error limit.

A [second experiment](CARRIERS.md) asks how accurately different marker panels can identify someone who carries a particular short stretch of DNA. It has its own controls. A pair can merit kinship follow-up while the location of any shared DNA remains unresolved.

## Reproduce the descriptive calculation

Run `python3 -B 07_evidence_calibration/verify.py` from the repository root. It checks the planned pedigree counts and [panel schedule](panels.tsv), verifies the four [input digests](outputs/inputs.tsv), reconstructs the two descriptive tables and compares them byte for byte. Add `--write` to regenerate them. The [source inventory and reproduction instructions](../06_kinship_benchmark/recovery/REPRODUCE.md) cover the original public data. No genotype files or network access are needed for this calculation.
