# Comparing PLINK and adaptive rankings

**The adaptive ranking selected more pairs with stable segments at both sizes.** Among 256 people, 20 of its 25 pairs passed the segment check, including all 12 that passed from PLINK's list. Subtracting the measured file conversion time left less than 0.2 seconds between the two searches at either size. GEEKOM completed one pass per size on 20 December 2026. Relationship labels stayed sealed.

## Which pairs passed?

Both searches ranked the same eligible pairs in each panel. A pair passed when the same 12-centimorgan stretch recurred on all markers and on transversions in at least 11 of 20 marker selections. The [panel records](outputs/plink_panels.tsv) give the list intersections and segment outcomes.

| People | Eligible pairs | On both lists of 25 | Passed from both lists | Passed only from adaptive list | Passed only from PLINK list |
|---:|---:|---:|---:|---:|---:|
| 128 | 7,493 | 16 | 6 | 4 | 0 |
| 256 | 30,406 | 15 | 12 | 8 | 0 |

At 256 people the lists differed by ten choices each. Eight of the adaptive ranking's ten choices passed, compared with zero of PLINK's ten. At 128 people the corresponding counts were four of nine and zero of nine. The smaller panel is a subset of the larger one. Both searches used the adaptive background model for the segment check, so these results measure how well each ranking anticipates that check. The [full study](DESIGN.md#reporting-limits) will assess recovery of relatives and errors independently.

## Where the time went

PLINK calculated all 32,640 distances in the larger panel in 0.473 seconds after conversion. The complete PLINK search also had to convert the packed calls, establish eligibility and fit the adaptive background for the common segment check. The [timings](outputs/plink_times.tsv) below start with the packed panel except for the first row, which starts with the converted files.

| Endpoint | 128 people, elapsed seconds | 256 people, elapsed seconds | 256 people, CPU seconds | 256 people, peak GiB |
|---|---:|---:|---:|---:|
| PLINK distances on converted files | 0.232 | 0.473 | 0.978 | 0.026 |
| PLINK distances including conversion | 2.614 | 3.892 | 4.396 | 0.834 |
| Adaptive top 25 | 2.901 | 6.670 | 6.669 | 0.853 |
| PLINK top 25 | 4.843 | 8.111 | 8.614 | 0.853 |
| Adaptive top 25 with segment checks | 4.070 | 8.548 | 25.359 | 0.854 |
| PLINK top 25 with segment checks | 6.640 | 11.839 | 22.921 | 0.853 |

On the larger panel the adaptive search finished 3.291 seconds sooner but used 2.438 more CPU seconds across workers. Conversion alone took 3.419 seconds. Subtracting that stage gives 8.420 seconds for PLINK with segment checks, compared with 8.548 for the adaptive search. At 128 people subtracting 2.382 seconds gives 4.258 versus 4.070 seconds. These calculations assume both input formats are already available. They reuse the measured stages. A single pass cannot resolve such small timing differences reliably.

Preparing the two subsets took 0.963 and 1.058 seconds respectively. Both complete searches still need the packed calls for the adaptive fit. The time saved by reusing converted files therefore depends on which inputs a study already holds.

## What the comparison measures

The [original pilot](CALIBRATION.md) supplied the reference roster and exhaustive segment measurements. The [capacity rule](DESIGN.md#review-at-equal-capacity) selects 1% of the eligible set, rounded up and capped at 25 pairs. Both panels reached the cap.

The [PLINK options](plink.args) request a square double-precision matrix of one minus identity by state. [Flat missingness correction](https://www.cog-genomics.org/plink/1.9/distance) gives equal weight to each jointly observed marker. With homozygous or missing calls only, a distance multiplied by overlap must be within 0.000001 of an integer mismatch count. Divide that count by overlap before ranking so roundoff cannot decide ties. A pair without overlap has no score. Use the ordered opaque identifiers `P0000`, `P0001` and so on as the tie keys. The PLINK comparison makes no pedigree calls.

| Measurement | Cost from the packed panel |
|---|---|
| Distance matrix | Show PLINK alone and with conversion. This stage covers all pairs. |
| Equal-size lists | Each search fits the common quality criteria from scratch. PLINK ranks by ascending mismatch. The adaptive search also fits the regional model and ranks by descending all-marker score. |
| Equal-size lists with segment checks | Each search repeats its ranking with a fresh fit. Both need the regional model to run the same all-marker and transversion segment check, including the original marker draws and diagnostic. |

For this calibration only, measure conversion and the PLINK matrix once per size. Add both stages once to each PLINK list total. Sum elapsed and CPU seconds across sequential stages and take the largest memory peak. Show subset preparation separately. Exclude the technical round trip and the independent audit. The [formal timing rounds](EFFICIENCY.md#measurement) repeat all required work independently. Timing the raw matrix alone cannot establish which search reaches the shared endpoint first.

## Verification and reproduction

The [compute-host audit](audit_plink.py) verified all 8,128 and 32,640 pairwise distances against direct counts on 457,999 and 512,007 markers respectively. The rebuilt rosters, packed calls and converted files matched the original digests. The audit reproduced both ordered lists from the original adaptive scores or direct mismatch counts. For every referral the disposition, intervals and both sets of marker votes matched the exhaustive results. The original pilot files remained unchanged.

Run `python3 -B verify.py` and `python3 -B pilot_costs.py` in this directory to check the compact records and reproduce the timing totals offline. The recorded run used the [registered procedure](DESIGN.md#development-calibration-before-the-full-study) and code at revision `39e0c007656c28c3f53ca2d214c36fb0f54412f0` on the same Ryzen AI Max+ 395 host as the first pilot. The executable came from a verified copy of the Ubuntu package below.

Use the [original environment and public source files](CALIBRATION.md#reproduction), including the original adaptive and sweep code. Set `ADAPTIVE_PY`, `ARCHIVE_DIR` and `PILOT_FILE` to absolute paths as before. Preserve the original calibration directory as `REFERENCE_WORK`. The audit reads its two `sweep/panel` directories. Neither READv2 nor an exhaustive rerun is part of this exercise.

Use the amd64 executable from [Ubuntu's PLINK 1.9 archive](https://archive.ubuntu.com/ubuntu/pool/universe/p/plink1.9/), version `1.90~b7.2-231211-1`. The [manifest](outputs/inputs.tsv) pins the executable itself. Set `PLINK_BIN` to its absolute path or extract a local copy without installing system packages by running the following once from this study directory.

```sh
mkdir -p work/tools
curl --fail --location --output work/tools/plink.deb \
  https://archive.ubuntu.com/ubuntu/pool/universe/p/plink1.9/plink1.9_1.90~b7.2-231211-1_amd64.deb
printf '%s  %s\n' e450cd0a67fd892abf1e34fe7143be19125eaca292201aa0c886f21b72fd3b54 work/tools/plink.deb | sha256sum --check - &&
  dpkg-deb --extract work/tools/plink.deb work/tools/noble
export PLINK_BIN="$PWD/work/tools/noble/usr/lib/debian-med/bin/plink1.9"
```

The following checks use compact metadata and 16 artificial samples only. They exercise missing data, exact ties, sample order, rank direction, capacity and corrupt output. They need Python with NumPy and the pinned executable.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B verify.py
"$ADAPTIVE_PY" -B test_plink.py
```

Run one size at a time on an available GEEKOM. The [launcher](pilot_run.sh) requires a new size directory, checks the binary, verifies the rebuilt inputs against the original pilot and uses the same 32 GiB, 19-minute per-stage ceiling, niceness 15 and 15-worker limit. Start with the smaller panel.

```sh
export REFERENCE_WORK="$PWD/work/calibration"
export CALIBRATION_WORK="$PWD/work/plink-calibration"
bash pilot_run.sh 128 plink
```

Check success, timing and memory before continuing with 256 people. Keep the original pilot read-only. Supply its actual location if different.

```sh
bash pilot_run.sh 256 plink
nice -n 15 "$ADAPTIVE_PY" -B audit_plink.py "$CALIBRATION_WORK" "$REFERENCE_WORK" \
  "$ARCHIVE_DIR/v66.p1_2M_compatibility.aadr.patch.PUB.snp" 128 256
```

A discrepancy in the audit blocks the timing comparison. Only the aggregate `plink_panels.tsv` and `plink_times.tsv` need to leave the compute host. Keep the original pilot records separate.
