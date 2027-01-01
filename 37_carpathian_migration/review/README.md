# A date error hid 63 reproducible comparisons at Rákóczifalva

The [original screen](../DESIGN.md) selected the same 12-centimorgan window for each of 63 pairs on replay. Their burial dates had prevented export. The archive had assigned BCE ranges to Avar burials. Using [Study 66's reviewed intervals](../../66_historical_metadata_and_pedigrees/outputs/birth_date_overrides.tsv) restores overlap for all 63 pairs, which involve 55 people. Eight of the nine revised burials participate. All 1,532 original panel links remain eligible, including 508 at this cemetery. The [candidate layer](outputs/evidence_layer.jsonl) contains only the 63 additional windows and their identity checks. The original panel remains intact.

The [replay](outputs/replay.tsv) rebuilds the background on 1,718 people and tests the 63 pairs and two controls. Both processing orders agree. For 59 pairs, all 20 priority draws supported the window. The other four windows received 16, 18, 19 and 19 votes. Each order processes the same draws. Across the 63 windows, 14,666 of 84,218 jointly observed single-allele calls differ, including 2,785 of 16,581 transversions. Each window has fewer mismatches than expected in both comparisons and excess agreement for both alleles. The smallest transversion comparison has 25 sites. The totals count pairwise observations, so relatives can contribute repeatedly.

These measurements support the original screen. The 0 and 2 codes represent a single observed allele. None of the compared sites has a heterozygous call, and none of the 55 participants appears among the [six people with diploid data](../outputs/stage3_bam_imputation_qc.tsv). Opposite diploid homozygotes remain unmeasured. The archive marks RKF136 as provisionally passing and gives no library treatment for that person. Retain that qualification for RKF136 and RKF148. No new parent, sibling, parental direction or specific chromosome copy follows from the layer.

The positive control A1821 and KFP-6 remains in the panel. Anapa-11 and Anapa-9 pass the genetic screen with 20 votes, but their calibrated intervals end in 994 CE and begin in 1024 CE, respectively. The remaining 30-year gap keeps this comparison out.

## Verification

Run from this directory. Set RELEASE to Genetic Networks collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b`. The compact check verifies every file in the collection and rebuilds the supplement from the archived [windows](../outputs/main_windows.tsv), [leads](../outputs/main_leads.tsv), roster, holds, maps and replay counts.

```sh
python3 -BS verify.py "$RELEASE"
```

For the numerical [replay design](DESIGN.md), supply the public [AADR v66.p1 files](../outputs/inputs.tsv) via ARCHIVE and an unused path via NEW. The replay used Python 3.13.18, NumPy 2.5.5 and SciPy 1.18.1 on Linux with gcc and zstd. It checks hashes and assay order before fitting. It compares the complete consensus and measured statistics at the original precision, with two serial comparisons before the worker pool closes. A mismatch stops the export.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B replay.py "$ARCHIVE" "$NEW" --workers 10
cmp outputs/replay.tsv "$NEW"
```
