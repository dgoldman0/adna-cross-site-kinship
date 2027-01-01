# Which burial dates can be used to order relatives?

The [Study 71 profiles](../outputs/unified_historical_profiles.tsv) preserve the dates used by the earlier studies. This [supplement](outputs/calendar.tsv) supplies four corrected conversions, a direct date and one conditional comparison. Use the release-bound rows produced by Genetic Networks for replay. The publication ranges support interval tests. They supply no revised means. Preserve unresolved dates and avoid inferring a burial date from the family relationship under test.

For comparisons of elapsed time, see the [effects of the revised ranges](RESULTS.md) and the [reproduction guide](REPLAY.md).

## Xingyi

[Wang et al., Table 1](https://doi.org/10.1126/science.adq9792) place M2, M3, M5 and M19 in the Bronze Age. Their calibrated years before 1950 agree within one year with the BCE text in the [Study 64 roster](../../64_global_coverage_expansion/05_east_asia_tibet_sw/outputs/people.tsv). The [cohort parser](../../64_global_coverage_expansion/common/prepare_aadr_cohort.py) interpreted those BCE labels as years before 1950 when the numeric means disagreed. Retain the explicit BCE labels. For M19 this places burial in 1873–1622 BCE and possible birth in 1973–1622 BCE. Its accepted sibling relationship with M18 then fits the calendar.

The same table places M11 and M14 at least 550 years apart despite listing first-degree kinship. Study 67 used nonoverlapping dates to orient this pair. Even the closest possible births are 451 years apart under the archive convention. Retain the genetic comparison and withhold a historical claim of direction until the dating materials and specimen assignments can be reconciled.

The [later local comparisons](../../64_global_coverage_expansion/10_unified_deep_sweep/outputs/final_disposition.tsv) already recovered measurements for seven of the eight date-deferred within-site Xingyi pairs involving a corrected person. M17 and M3 lost support with local peers. Their revised dates cannot undo that result. The ninth deferred comparison, M2 and M5, already had overlapping dates. None needs a second export on calendar grounds.

## Qulongsazha and Yasynuvatka

[Bai et al., Table S1, row 38](https://ars.els-cdn.com/content/image/1-s2.0-S0960982224005815-mmc2.xlsx) report 1670 ± 30 radiocarbon years BP for QLSZ2, calibrated to 1693–1420 years before 1950, and age 30–35 years at death. Burial in 257–530 CE gives birth in 222–500 CE. This resolves the calendar conflict with QLSZ1 but introduces one with QLSZ12. Both parents have contextual dates, and the trio still lacks one feasible chronology. [The site account and Figure 4](https://www.sciencedirect.com/science/article/pii/S0960982224005815) also call the BCE assignments in the second family into question. The direct date belongs to QLSZ2 alone. Published labels link QLSZ10 to QLSZ5, QLSZ1 to QLSZ11 and QLSZ4 to QLSZ6. Preserve those assay distinctions.

The two public records for burial 55 at Yasynuvatka quote the same determination, Beta-445802, 6650 ± 30 BP. The retained assay ukr161.TW uses 5630–5484 BCE. The ukr161.SG annotation and [Mattila et al., Supplementary Data 1, rows 55–57](https://static-content.springer.com/esm/art%3A10.1038%2Fs42003-023-05131-3/MediaObjects/42003_2023_5131_MOESM4_ESM.xlsx) report 5209–5005 BCE under a 500-year reservoir correction. Under that assumption, the recorded parent ukr159 and child ukr161 fit the calendar. Supplementary Data 16 assigns zero offset to the group containing ukr159, while Data 1 uses 500 years for both. The last row of the supplement is a **sensitivity comparison**. The discrepancy and missing nitrogen isotope value for ukr161 preclude treating the offset as independently measured. The second assay supplies no replication of the burial date.

Run `python3 -BS verify.py` in this folder to check the original study table digests, identifiers and conversions. Verification uses the transcribed values above. It does not recalibrate radiocarbon determinations or replace the source publications.
