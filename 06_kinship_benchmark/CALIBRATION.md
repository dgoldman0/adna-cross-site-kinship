# Calibrating the cost of Study 6

**GEEKOM completed the two-panel pilot in about 14 minutes**, from creating the first subset through the last timed check. Software installation and the final audit were separate. At 256 people the wider adaptive search took 12.4 seconds. Testing every eligible pair took 54.8 seconds. READv2 took 8 minutes 38 seconds including conversion. The two detectors produce different kinds of calls. No relationship labels were used to judge either detector.

| Search from the packed panel | Elapsed seconds, 128 people | Elapsed seconds, 256 people | CPU seconds, 256 people | Peak GiB, 256 people |
|---|---:|---:|---:|---:|
| Adaptive genome-wide flag | 3.18 | 7.00 | 8.69 | 0.85 |
| READv2 native call including conversion | 124.53 | 517.85 | 517.80 | 9.19 |
| Ordinary filter and segment checks | 4.17 | 9.08 | 34.10 | 0.85 |
| Wider filter and segment checks | 4.42 | 12.38 | 83.21 | 1.00 |
| Exhaustive segment checks | 14.52 | 54.79 | 657.80 | 1.24 |
| READv2 and adaptive segment checks, summed stages | 129.49 | 529.25 | 582.39 | 9.19 |

At 256 people the exhaustive scan used 658 CPU seconds in 55 elapsed seconds, averaging about 12 cores. READv2 used about one core. The exhaustive scan therefore consumed more total CPU time despite finishing sooner. Widening the ordinary filter added 1,322 segment checks for 3.31 more elapsed seconds in this pass. Comparing the two times cannot establish an average cost per additional pair because both fits incur setup costs and the number of repeated marker draws varies.

## What was measured

The [registered pilot](DESIGN.md#development-calibration-before-the-full-study) used two nested subsets of the [corrected Americas roster](../05_americas/continent/outputs/people.tsv). Both are development panels. No family label, new population, network expansion or investigator choice entered the timing comparison. All times are from a single pass per stage. These measurements answer a scheduling question. They cannot establish comparative sensitivity or how many relationships were previously unknown.

[The panel records](outputs/calibration_panels.tsv) bind each cohort to its roster, packed genotypes, converted marker data and measured outputs. [The timing records](outputs/calibration_times.tsv) give elapsed seconds, total CPU seconds across child processes and peak memory per stage. A fresh Linux control group measured the entire job, including its small monitoring process and any charged file cache. The largest process's resident memory is also recorded. The scanner used up to 15 workers. READv2 ran its default serial pair loop. Comparing CPU seconds separately from elapsed time shows the contribution of parallelism.

The clock starts with the subset in the existing Study 5 packed format. READv2 timings include conversion to PLINK and the native computation. Each adaptive search loads the same panel, refits the background and compiles its kernels from scratch. The native adaptive flag includes identity and allele checks. The ordinary and wider paths additionally test segment recurrence on their referrals. The exhaustive path includes checkpoint recording and the original sweep's interval replay. For READv2 follow-up the scanner refits the adaptive background on the full panel and checks the eligible referrals. The combined time adds this stage to the one measured conversion and READv2 call. The full study would repeat READv2 independently for that path.

| People | Retained markers | All pairs sent to READv2 | Ordinary referrals | Wider referrals | READv2 referrals eligible for the common check | Exhaustive segment checks |
|---:|---:|---:|---:|---:|---:|---:|
| 128 | 457,999 | 8,128 | 20 | 204 | 309 of 329 | 7,493 |
| 256 | 512,007 | 32,640 | 63 | 1,385 | 893 of 1,103 | 30,406 |

Creating each subset from the existing matrix took 0.95 and 1.06 seconds respectively. The [cost calculator](pilot_costs.py) reports these separately from the search. Conversion to PLINK took 2.37 and 3.42 seconds. READv2 itself took 122.16 and 514.42 seconds. The search times exclude the technical conversion check, downstream audit, prior downloads, rebuilding the original archive, setup of the software environment and human review. The full benchmark still requires randomized repeats, resource accounting for peak storage and preparation from source.

## Scheduling estimates

The two READv2 processes handled about 66.5 and 63.4 pairs per second. Their inputs contained 457,999 and 512,007 retained markers. The [full Americas fit](../05_americas/continent/outputs/setup.tsv) retained 616,974. Larger arrays, different overlap, memory pressure and more referrals can all change the timing.

The following scenarios estimate capacity for the [planned efficiency comparison](EFFICIENCY.md). They extend the two observed rates unchanged to the specified number of pairs. The ranges show the two assumptions. They have no confidence level. Memory uses a straight line through the two measured READv2 peaks as a function of pair count. This projection is especially uncertain at the two largest sizes.

| Largest panel included | Cumulative READv2 hours for three rounds at every included size | Projected READv2 peak at that size |
|---:|---:|---:|
| 256 people | 1.02–1.07 | 9.19 GiB measured |
| 512 people | 4.30–4.51 | 35 GiB |
| 1,024 people | 17.42–18.27 | 138 GiB |
| 1,223 people | 36.14–37.89 | 197 GiB |

The full schedule calls READv2 twice per size per round, once alone and once alongside segment testing. The 8,655,678 pair evaluations account for the last row. These hours cover READv2 computation only. The largest two memory estimates exceed the host's 122 GiB. Treat their feasibility as unresolved. A second machine could handle separate jobs, but a single default READv2 process needs its working memory on one host.

For a rough whole-study budget, the 120 simulated panels add 745,920 pair evaluations at one READv2 pass per panel. As an illustration, a public roster of 400 people split equally across four sites would add 99,600 pairs per pooled and local replay. Four scripted and nine procedural replays would bring the combined total to 10,696,398 pair evaluations. The two pilot rates imply **45–47 hours for READv2 alone** under that assumption. The public roster is still provisional. Additional costs include conversion, adaptive fits, pedigree generation, agent and human review, preparation and validation.

## Verification

The [compute-host audit](audit_calibration.py) verified all 8,128 and 32,640 READv2 overlap and mismatch counts against the input calls. It matched the scanner's overlap counts, eligibility and pair indices. The separately fitted searches reproduced native dispositions, original intervals and marker votes on the corresponding pairs in the exhaustive scan. A pair outside the adaptive quality limits can still have a READv2 result. The masks removed no repeated positions or heterozygous calls from these two subsets. All converted genotypes and missing calls survived the round trip.

## Reproduction

Use a fresh checkout with the public [Study 5 reconstruction](../05_americas/continent/REPRODUCE.md) available on Linux. The [manifest](outputs/inputs.tsv) records the input digests. The two `all` files come from `05_americas/continent/work/unique/`. Use the scripts in this directory with the adaptive toolkit and sweep sources at revision `8237f4d`. The pilot used a Ryzen AI Max+ 395 with 122 GiB of host memory visible to Linux, a 32 GiB ceiling per stage, no swap for the job, niceness 15 and one numerical library thread per worker. The [measurement wrapper](measure.py) requires a separate cgroup v2 service for each stage.

From this directory, supply absolute paths in `ADAPTIVE_PY` for the Python interpreter, `ARCHIVE_DIR` for the public marker directory and `PILOT_FILE` for the Stage 2 script from revision `b33aee7`. The adaptive environment used Python 3.13.18, NumPy 2.5.5 and SciPy 1.18.1. The following commands recreate the isolated environment for [READv2 v2.01](https://github.com/GuntherLab/READv2/blob/73739bef65b3725315417e70ad8edf6aca21f7b3/READ2.py). The [stage launcher](pilot_run.sh) checks the source digest before use.

```sh
export CALIBRATION_WORK="$PWD/work/calibration"
mkdir -p "$CALIBRATION_WORK/tools"
tools="$CALIBRATION_WORK/tools"
curl --fail --location --retry 2 -o "$tools/READ2.py" \
    https://raw.githubusercontent.com/GuntherLab/READv2/73739bef65b3725315417e70ad8edf6aca21f7b3/READ2.py
uv venv --python 3.11.18 "$tools/.venv"
uv pip install --python "$tools/.venv/bin/python" numpy==1.26.4 pandas==2.2.3 \
    matplotlib==3.9.4 plinkio==0.9.8
```

Use a new working directory for every independent replay. The pilot first measured the two panel sizes in ascending order, then timed the adaptive detector alone and the follow-up of READv2 calls. Check the smaller panel's runtime and memory before proceeding to the larger one.

```sh
bash pilot_run.sh 128 prepare convert roundtrip read ordinary wide sweep
bash pilot_run.sh 256 prepare convert roundtrip read ordinary wide sweep
bash pilot_run.sh 128 native follow
bash pilot_run.sh 256 native follow
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 "$ADAPTIVE_PY" -B audit_calibration.py "$CALIBRATION_WORK" \
    "$ARCHIVE_DIR/v66.p1_2M_compatibility.aadr.patch.PUB.snp" 128 256
```

The audit writes two compact tables under the working directory. The [offline checker](verify.py) checks the recorded versions under `outputs/`, independently reconstructs roster selection from the public metadata and checks the stage counts and timing boundaries. The cost calculator reads only the compact records.

```sh
python3 -B verify.py
python3 -B pilot_costs.py
```
