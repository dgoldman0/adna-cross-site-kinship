# Recovery of 63 Reproducible Screening Windows at Rákóczifalva Under Corrected Burial Dates

In the [original Study 37 screen](../DESIGN.md), `63` pairs at Rákóczifalva passed every genetic criterion yet were withheld from export because the archive assigned BCE date ranges to Avar-period burials. Applying [Study 66's reviewed burial intervals](../../66_historical_metadata_and_pedigrees/outputs/birth_date_overrides.tsv) restores calendar overlap for all `63` pairs (`55` individuals, including eight of the nine burials with revised dates) while keeping all `1,532` original panel links eligible (`508` at Rákóczifalva). The resulting [candidate evidence layer](outputs/evidence_layer.jsonl) exports only those `63` recovered `12 cM` windows and their identity checks, leaving the original panel unchanged.

The [replay](outputs/replay.tsv) refits the `1,718`-person background and evaluates all `63` pairs alongside two controls under both processing orders, which agree identically: `59` pairs receive `20/20` priority draws on the recovered window, and the remaining four receive `16`, `18`, `19`, and `19` votes across the same draws. Pooled across all `63` windows (counting pairwise observations, to which relatives can contribute repeatedly), `14,666 / 84,218` jointly observed single-allele calls differ (`2,785 / 16,581` transversions, minimum `25` transversions per window), with every window showing fewer mismatches than expected and positive excess agreement for both alleles on all sites and transversions separately.

Because these `0/2` calls represent single sampled alleles—with zero heterozygous calls observed and none of the `55` participants among the [six individuals with diploid BAM imputation](../outputs/stage3_bam_imputation_qc.tsv)—opposite diploid homozygotes remain unmeasured, and the layer adds no new parent–child edge, sibling assignment, pedigree direction, or single-copy haplotype proof. Retain the archive's provisional-pass and unspecified-library-treatment qualifications on `RKF136` (and comparisons involving `RKF136` and `RKF148`). Both controls behave as specified: `A1821 × KFP-6` remains in the panel, while `Anapa-11 × Anapa-9` clears the genetic screen at `20/20` votes yet stays excluded by the `30`-year gap separating their calibrated intervals (`994 CE` vs. `1024 CE`).

## Verification

From this directory, set `RELEASE` to `genetic-networks` collection `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` to verify every collection file and rebuild the evidence layer from the archived [windows](../outputs/main_windows.tsv), [leads](../outputs/main_leads.tsv), roster, holds, maps, and replay counts:

```sh
python3 -BS verify.py "$RELEASE"
```

To execute the full numerical [replay](DESIGN.md) (originally run under Python 3.13.18, NumPy 2.5.5, and SciPy 1.18.1 on Linux with `gcc` and `zstd`), pass the pinned public [AADR v66.p1 files](../outputs/inputs.tsv) as `ARCHIVE` and an unused output path as `NEW`. The script verifies hashes and assay ordering before fitting, checks every consensus window and statistic at original precision, runs two serial worker checks prior to teardown, and aborts on any mismatch:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
python3 -B replay.py "$ARCHIVE" "$NEW" --workers 10
cmp outputs/replay.tsv "$NEW"
```
