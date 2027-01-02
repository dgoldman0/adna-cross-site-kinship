# Akbari capture panel

The [admission rules](DESIGN.md) separate measurements from candidates for further study. The [roster](outputs/people.tsv) preserves the source assay and the identifier used in Genetic Networks. The [source table](outputs/inputs.tsv) records the published accessions and digests. Only a mean date and broad region are available. A blank site or calendar bound indicates missing information.

The [panel](outputs/panel.jsonl) contains 9,371 people and 237 intervals within the cohort. The [additional evidence](outputs/evidence_layer.jsonl) contains 361 intervals with earlier panels. The [measurements](outputs/measurements.tsv) point to the original [joint](../screen/outputs/tracts.tsv) and [local](../north_africa/outputs/tracts.tsv) rows by line number including the header. The 29 intervals involving I23941 and two people in the Armenian panel remain available here. The earlier Armenian links use a different genetic map.

The [family records](outputs/pedigrees.jsonl) preserve eight identity holds involving 13 people. Their endpoints contribute no new links or leads. Of the remaining 1,405 [strict nominations](outputs/leads.tsv), 11 have measured segments, leaving 1,394 leads. The other measured pairs came from the additional tests. A lead gives no degree or direction. The date comparisons and local population limitations in the [original study](../screen/README.md) apply throughout.

Run `python3 -BS verify.py` for the offline checks. In a checkout with the original Genetic Networks collection, use the commands below to reproduce the export and recheck the comparison map. The [subset tool](subset.py) selects the same capture rows for the shared genotype bundle. It keeps the held records for release-aware exclusion during analysis.

```sh
BASE="$REGISTRY/releases/5d425938e5e2fcfd1a4af90c77b7a8faa437fa19b6bc5e8adb6f177e433e0fd2"
python3 -BS export.py "$BASE"
python3 -BS verify.py "$BASE"
```
