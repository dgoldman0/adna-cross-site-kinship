# Comparing PLINK and adaptive rankings

**The two-panel calibration is pending.** How quickly can PLINK compute all pairwise distances? Does any time advantage persist when each search must return the same number of eligible pairs and test them for shared stretches of DNA?

## What the comparison measures

The [original pilot](CALIBRATION.md) leaves 7,493 eligible pairs among 128 people and 30,406 among 256. Each ranking therefore gets 25 slots at each size under the [capacity rule](DESIGN.md#review-at-equal-capacity). Keep the relationship labels sealed. Report how many pairs appear on both lists and how many referrals survive the same segment check. The [full study](DESIGN.md#reporting-limits) will measure recovery and errors.

The [PLINK options](plink.args) request a square double-precision matrix of one minus identity by state. [Flat missingness correction](https://www.cog-genomics.org/plink/1.9/distance) gives equal weight to each jointly observed marker. With homozygous or missing calls only, a distance multiplied by overlap must be within 0.000001 of an integer mismatch count. Divide that count by overlap before ranking so roundoff cannot decide ties. A pair without overlap has no score. Use the ordered opaque identifiers `P0000`, `P0001` and so on as the tie keys. The PLINK comparison makes no pedigree calls.

| Measurement | Cost from the packed panel |
|---|---|
| Distance matrix | Show PLINK alone and with conversion. This stage covers all pairs. |
| Equal-size lists | Each search fits the common quality criteria from scratch. PLINK ranks by ascending mismatch. The adaptive search also fits the regional model and ranks by descending all-marker score. |
| Equal-size lists with segment checks | Each search repeats its ranking with a fresh fit. Both need the regional model to run the same all-marker and transversion segment check, including the original marker draws and diagnostic. |

For this calibration only, measure conversion and the PLINK matrix once per size. Add both stages once to each PLINK list total. Sum elapsed and CPU seconds across sequential stages and take the largest memory peak. Show subset preparation separately. Exclude the technical round trip and the independent audit. The [formal timing rounds](EFFICIENCY.md#measurement) repeat all required work independently. Timing the raw matrix alone cannot establish which search reaches the shared endpoint first.

## Reproduction on the compute host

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

The [audit](audit_plink.py) recounts mismatches from the masked calls, reconstructs both rankings independently and checks eligibility, referral order, interval coordinates, dispositions and both sets of marker votes against the exhaustive pilot. A discrepancy blocks the timing comparison. Only the aggregate `plink_panels.tsv` and `plink_times.tsv` need to leave the compute host. Keep the original pilot records separate.
