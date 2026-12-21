# A possible fourth relative at Hajji Firuz

An adult man from the F10 bin burial at Hajji Firuz in northwestern Iran, catalogued as I2328, matched each member of a reported three-person family more closely than expected in the regional screen. **Only his comparison with I4351 passed in all three reference populations.** No comparison involving I2328 produced a reproducible segment. The evidence warrants keeping this pair for review. His place in the family remains uncertain.

## Which people are involved?

The [excavation and relatedness account](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2019_Science_NarasimhanPatterson_CentralSouthAsia_Supplement.pdf#page=94), pages 93–94, describes a prenatal or neonatal burial in F10 (I2323) and two people from F11 (I4349 and I4351). The final summary reports second- to third-degree relationships among all three. The specimen description, final summary and archive agree on the identifier I4349 despite inconsistent numbers earlier in the account. The investigators report a genetic sex of female for I4351 and an earlier skeletal assessment of male. We used the genetic assignment.

I2328 is skull 7 from F10 B1. His tooth yielded data for 27,960 of the targeted markers, below the main sample minimum of 50,000. [Southern Arc Data S1](https://doi.org/10.1126/science.abm4247), row 383, identifies the same specimen and five libraries and reports no detected relative. This table and the archive agree on sex and calibrated date. Their mitochondrial assignments are K1b1a and K1b1.

We compared him with a second adult male in F10 B1, I4241, as a check on resemblance within the burial group. The selected shotgun assay for I4241 and the published combined assay in row 382 share one library. We excluded his alternative capture assay under the one-assay rule. The [specimen comparison](outputs/specimens.tsv) preserves both sets of identifiers and lineage assignments.

## How the reference sample affects the result

The first pair of scores in each row comes from the original [supplementary search](../README.md#lower-coverage-and-identity-checks). We then repeated the fit with Iran and Iraq alone and again with the subset whose mean dates are 2000 BCE or earlier. Each cell gives the standardized deficit in mismatches for all markers followed by the deficit for transversions. Larger positive scores indicate closer matches than the fitted background predicts. Bold cells pass the complete genome-wide checks.

| Comparison with I2328 | Regional sample, 151 people | Iran and Iraq, 112 | Earlier Iran and Iraq, 69 |
|---|---:|---:|---:|
| I2323, F10 | **4.58 / 2.99** | **4.51 / 2.95** | 2.64 / 2.07 |
| I4349, F11 | **5.91 / 2.81** | **5.81 / 2.71** | 3.26 / 1.78 |
| I4351, F11 | **8.46 / 3.84** | **8.26 / 3.80** | **5.68 / 2.85** |
| I4241, F10 | 1.97 / −0.40 | 1.93 / −0.36 | 0.77 / −0.96 |

The screen requires scores of at least 4.43 overall and 2 on transversions, an overall mismatch rate no greater than 95% of expectation, and allele and identity checks. In the earliest fit, I2328 and I4351 shared observations at 12,445 markers, including 2,301 transversions. Their mismatch rate was 89.7% of expectation. I4241 failed the allele check against I2328 in every fit. His comparisons with the three known relatives also fell below the genome-wide criteria. His actual degree of relationship to the group is unknown.

The family itself provides a stronger control. All three reported pairs had genome-wide evidence and a reproducible segment in the main study and both restricted fits. The [comparison table](outputs/comparison.tsv) separates these main-sample measurements from the lower-coverage tests. Including all other comparisons involving I2328, 96 of 117 planned comparisons had enough data in the [Iran and Iraq fit](outputs/iran_iraq.tsv), as did 56 of 74 in the [earlier fit](outputs/early.tsv). None of the other sites contributed a lead.

The archive's calibrated radiocarbon intervals for I2328 (6020–5889 BCE) and I4351 (6065–5889 BCE) overlap extensively. The range for I4349 (5891–5720 BCE) overlaps that of I2328 only at the boundary. The genetic scores do not incorporate these dates. All three fits reuse the same material, and changing the background changes the usable markers too. The [follow-up design](DESIGN.md) tests sensitivity to those choices. The low coverage, lack of a repeated segment and contrary published finding preclude assigning a relationship degree or adding a network link.
