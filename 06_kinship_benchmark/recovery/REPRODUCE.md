# Reproducing the two recovery tests

The [protocol](DESIGN.md) defines eligibility and the test endpoints. The cohort selection and three engine invocations are at commit `397836a`. Commit `ff970e8` adds the assessment programs. The parent study's [calibration](../CALIBRATION.md#reproduction) and [PLINK instructions](../PLINK.md#verification-and-reproduction) identify the binaries and dependencies. No timings from these shared-host runs enter the speed study.

## Public files

Use the [manifest](outputs/inputs.tsv) to check the four public [Allen Ancient DNA Resource files](https://doi.org/10.7910/DVN/FFIDCW), archived Stage 2 engine, READv2 script, PLINK executable and supplements. The loader reads the v66.p1 compatibility patch in the original order. Its 2M matrix contains the calls used by all three searches.

* The Swedish inventory and pairwise estimates are derived from [Seersholm et al., Nature (2024)](https://doi.org/10.1038/s41586-024-07651-2), [Tables S1 and S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11291285.1/41586_2024_7651_MOESM4_ESM.xlsx). The investigators used ngsRelate on imputed transversions. They also evaluated earlier READ software during method selection.
* The Austrian inventory, quality checks and estimates are derived from [Wang et al., Nature (2025)](https://doi.org/10.1038/s41586-024-08418-5), [Tables S1, S4 and S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC11864967.1/41586_2024_8418_MOESM3_ESM.zip) and the [supplementary methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC11864967.1/41586_2024_8418_MOESM1_ESM.pdf). Table S4 reports within-cemetery estimates. The primary paper control takes the leading KIN category above the authors' likelihood threshold. BREADR supplies a separate comparison.
* Both articles credit their open material under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The derived tables join the published estimates to the selected archive individuals, collapse repeated assertions and report aggregate recovery by method. Public sequence accessions are PRJEB76142 and PRJEB76548. No sequence download is required.

## Isolated execution

On 20 December 2026 the host started preparing the first coded fit at 14:09:49 UTC and finished the last READv2 pass at 15:40:52 UTC. The interval covers 91 minutes of shared machine use across both populations. It excludes the initial public-data extraction and final audits. The Vienna service reached an observed memory peak of 45,350,232,064 bytes (42.2 GiB) during the pooled READv2 pass. Predictions were [locked](outputs/prediction_lock.tsv) at 15:41:39 UTC and the [comparison recorded](outputs/release.tsv) at 15:41:48 UTC.

Use the compute host with the benchmark and its sibling studies in their original relative layout. A fresh work directory needs a sources subdirectory containing the three published supplementary files above. Give the preparation step the public archive through ARCHIVE_DIR. Use absolute paths. Run the following in the recovery directory. The numerical environment used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1 and GCC/G++ 15.2.0. READ_TOOLS holds the checked READ2.py and its .venv with Python 3.11.18, NumPy 1.26.4, pandas 2.2.3, plinkio 0.9.8 and matplotlib 3.9.4.

```bash
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export SNP_FILE="$ARCHIVE_DIR/v66.p1_2M_compatibility.aadr.patch.PUB.snp"
export CODED="$WORK/coded"
nice -n 15 "$ADAPTIVE_PY" -B test_padding.py
nice -n 15 "$ADAPTIVE_PY" -B test_recovery.py
nice -n 15 "$ADAPTIVE_PY" -B assemble.py "$ARCHIVE_DIR" "$WORK"
nice -n 15 "$ADAPTIVE_PY" -B references.py "$WORK" "$ARCHIVE_DIR"
```

The restricted directory contains the roster key, assay audit, source references and degree assignments. Keep it outside the evidence available to scoring. Run each population separately under a Linux user service with 64 GiB maximum memory, no swap, a four-core CPU quota and niceness 15. These resource settings limit interference with other tasks. Use an available host with at least 110 GB free disk, 86 GiB available memory before the largest pass and sufficient processor capacity. The runner checks available resources before each stage. A full pass uses four scanner workers alongside one serial READv2 process.

```bash
for pop in S V; do
    systemd-run --user --wait --pipe --working-directory="$CODED" \
        -p MemoryMax=64G -p MemorySwapMax=0 -p Nice=15 -p CPUQuota=400% -p UMask=0077 \
        -E ADAPTIVE_PY="$ADAPTIVE_PY" -E PLINK_BIN="$PLINK_BIN" -E READ_TOOLS="$READ_TOOLS" \
        -E SNP_FILE="$SNP_FILE" -E PILOT_FILE="$PILOT_FILE" -E CODED="$CODED" \
        /bin/bash "$PWD/launch.sh" "$pop" || exit 1
    nice -n 15 "$ADAPTIVE_PY" -B predict.py "$CODED" "$pop" || exit 1
done
nice -n 15 "$ADAPTIVE_PY" -B predict.py "$CODED" lock
nice -n 15 "$ADAPTIVE_PY" -B assess.py "$WORK" "$WORK/release"
nice -n 15 "$ADAPTIVE_PY" -B diagnostics.py "$WORK" "$WORK/release"
```

Preserve the original output area. A repeated launch in the same coded directory checks completed stage digests and continues pending work. It can reuse checksummed segment blocks. READv2 must restart an incomplete panel. The original calculation began as two detached services, each subject to these same limits. The first reference extraction encountered a header because the workbook includes blank rows above the Austrian labels. The corrected version uses actual spreadsheet row numbers. It sealed the references separately during the Swedish run. The unit of blinding is the scoring program. The operator prepared both packages, knew the populations and saw examples in the published text.

Before comparison, the audit reconstructs observed and mismatched calls, ranking order and segment votes from both sets of marker draws. It checks every unordered pair, including missing calls. A missing or changed seal prevents the join. The final diagnostic step uses the same sealed files to examine marker overlap and Swedish source consistency after unsealing. It makes no changes to the prediction or control lists.

Run `python3 -B verify.py` in this directory for the archived release. It checks the exported counts, lists and digests against the twenty tables from the original host. A fresh execution has new timestamps and seal digests. Compare its scientific tables separately, leaving the archived files intact. Rechecking the biological measurements themselves requires the original calls and compute-host audit.
