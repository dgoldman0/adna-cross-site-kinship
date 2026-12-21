# Can the wider Eastern Mediterranean sample connect to the Middle East?

The [first Middle East study](../README.md) scored 797 Levantine pairs with overlapping date ranges. This extension asks whether other Eastern Mediterranean sites contribute close family leads and whether an interval gap of at most 50 years matters for the Levant. All selections precede this extension's measurements. The [input manifest](outputs/inputs.tsv) pins the public archive, rosters, earlier scores and controls.

## People and comparisons

Use the 137 main profiles from Study 20 with the 424 people from the Study 4 pooled fit. Omit the six peers used only for the earlier population contrast. Keep the original assays, archive intervals, family labels and damage flags. Check Master IDs, assay IDs, source indices, locality plus skeletal code, sex, available library names, mitochondrial and Y lineages and family annotations. On all 22 autosomes require observations on each chromosome and hold a pair if its maximum mismatch relative to the different-family median is at most 0.65. Stop for review on any such alert except the previously identified Liarsang-Bon twins IRN23 and IRN25. The twins' mutual comparison remains outside the search. Withhold any pair missing a chromosome. Review every qualifying cross-study pair against the specimen and family tables in the original publications before any claim of novelty.

Use the full signed burial ranges for date gaps and keep archive dates fixed across fits. These give opportunities for contemporaneity. Context dates, relative dates and even calibrated ranges can span many generations. Also report directly dated pairs without archive warnings, mean date gaps and distances where coordinates exist. The [plan](outputs/plan.tsv) separates four groups.

| Group | Definition | Planned pairs |
|---|---|---:|
| Overlap | Overlapping dates with Anatolia, the Balkans or five other historical profiles | 2,301 |
| Near | Bronze Age or historical Levant, positive gap of 1–50 years | 185 |
| Repeat | Every previously scored overlapping Levantine pair from Study 20 | 797 |
| Control | 44 recorded Middle East pairs, eight Bronze Age pairs, the two Qornet relatives and two Hvar pairs | 55 |

One damage-restricted Anatolian profile accounts for two planned comparisons, leaving at most 2,299 eligible in the first group. Flag the six pairs already available in the earlier Mediterranean independent searches. The earlier calculations used different backgrounds. Do not count repeat observations as independent replications. The nearest-date extension is exploratory and does not change the first study's endpoints.

## Analysis and decision rules

Apply the [Study 20 procedure](../DESIGN.md) to the 561 people and repeat with only 321 from the Middle East, the Levant and Anatolia. The smaller fit covers the same 757 Anatolian and 982 Levantine targets plus 53 controls. It tests sensitivity to the larger reference sample. Fit background estimates separately using three chromosome rotations. Omit chromosome 18 from both screens because it informed earlier searches. Require at least 3,000 shared markers overall and 600 transversions, stable predictions and the existing identity and allele checks. For both marker sets score every eligible target. Preserve all failures and mark the exploratory comparisons reaching 1.5 overall and 0.5 on transversions after checks.

Retain every genome-wide lead with a standardized mismatch deficit of at least 4.43 overall and 2 on transversions, with mismatch at most 95% of expectation overall. Report separately the subset with a joint interval covering one fixed 12-centimorgan window in at least 11 of 20 priority repetitions. Retain the density controls and test the residual mismatch after removing the window's chromosome, holding expectations fixed. Check the locations of repeated windows across fits. Report subthreshold sharing and prior measurements separately. For any qualifying lead check source identities, dates, controls, sensitivity and the evidence for each endpoint in the portable networks. No classification by descent, automatic graph link or assignment of degree follows from the scores.

Run two sequential low-priority passes on the compute host with 12 and nine workers and reversed target order, using the cached archive. Allow 5–10 minutes total and under 3 GB of temporary disk. Compare the two measurement sets byte for byte. Only the compact tables return to the research checkout.
