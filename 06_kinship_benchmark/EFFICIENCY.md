# Efficiency and scale

How many people can each method search in a fixed time, and what does it recover for the effort? Compare the detectors at their native output and the searches at the same segment endpoint. Report scientific performance and resource use side by side.

## Why measure the searches separately?

Two [Study 5 sweeps](../05_americas/README.md) provide historical timings on GEEKOM. Each row uses the pair count from the fit that was timed. Both exclude preparation, export and verification.

| Pooled fit | People | Pairs tested for segments | Scan time |
|---|---:|---:|---:|
| [Six areas](../05_americas/sweep/README.md#reproduction-and-records) | 803 | [302,750](../05_americas/sweep/outputs/summary.tsv) | 478 seconds |
| [Corrected Americas](../05_americas/continent/REPRODUCE.md) | 1,223 | [707,651](../05_americas/continent/README.md#what-the-additional-people-changed) | 1,218 seconds |

The expanded fit scored 304,157 pairs among the original 803 people under the new background. Across the full 1,223-person roster, the ordinary, wider and exhaustive searches would have recovered 105, 138 and 139 recorded pairs from 400, 13,510 and 707,651 referrals respectively. Only the exhaustive search has a measured time for that roster. Both filters still require genome-wide work across the roster. A reduction in referrals alone cannot establish the time saved.

## Matched workloads

Use the [corrected Study 5 roster](../05_americas/continent/outputs/people.tsv) and [public inputs](../05_americas/continent/outputs/inputs.tsv) at revision `8237f4d61e2418406ad21a812593b79d654d8999` as a development workload. Carry forward its identity corrections and eligibility rules. Sort people by the SHA-256 digest of the UTF-8 string `study6-scale-v1|` followed by their exact master ID, breaking ties by that ID. Take nested prefixes of [128, 256, 512, 1,024 and 1,223 people](scaling.tsv), then restore original roster order within each prefix. Keep control labels outside all scoring and timing decisions. Freeze the selected IDs and hashes before measuring.

Rebuild each size independently. Within a size, supply identical calls, masks and pair opportunities. Record marker and overlap counts, eligibility and withheld reasons again. These panels share people and differ in sample composition. They test computational scale on this workload. The [simulations and prospective panel](DESIGN.md) provide separate accuracy evidence.

| Timed path | Work required from the prepared calls | Endpoint |
|---|---|---|
| `adaptive_flag` | Fit the adaptive detector and apply its ordinary trigger and native safeguards | Genome-wide flags |
| `read_native` | Convert input and run READv2 with the registered defaults | Native relationship calls |
| `adaptive_trigger_stable` | Fit the adaptive detector and check ordinary referrals | Stable pairs |
| `read_native_stable` | Run READv2, fit the adaptive background needed by the shared check and check eligible READv2 referrals | Stable pairs |
| `adaptive_wide_stable` | Fit the adaptive detector and check wider referrals | Stable pairs |
| `direct_stable` | Fit the adaptive detector and check every scorable pair | Stable pairs |
| `adaptive_top` | Fit the adaptive detector and rank eligible pairs by regional score | Fixed number of referrals |
| `plink_top` | Convert input, compute PLINK distances, fit the common eligibility rules and rank by mismatch | Same number of referrals |
| `adaptive_top_stable` | Repeat the adaptive ranking and test its referrals | Stable pairs |
| `plink_top_stable` | Repeat the PLINK ranking, fit the regional background and test its referrals | Stable pairs |

Each path pays its own conversion, model fitting, required checks and output costs. Preserve both marker sampling schemes for joint positives. Count a required repeated check as work and a pair only once in the endpoint. Stop at the stated endpoint. Charge subsequent family ranking, automatic selection, local refits and review separately when performed. Include all necessary comparison pairs in those costs. The common segment check depends on the adaptive model even when READv2 or PLINK supplies the referrals.

For the last four paths use the [adaptive and PLINK comparison set and capacity](DESIGN.md#review-at-equal-capacity). Record the PLINK matrix calculation separately with and without conversion. These stage times measure how quickly the program computes distances. The time to an eligible list also includes computing overlap, fitting the common quality criteria and ranking. Both segment paths pay for a fresh regional fit. Compare elapsed and CPU time at each matched endpoint, list overlap, referrals lost at the segment check and control recovery where labels are available. Keep the original six paths and the READv2 capacity comparison intact.

## Measurement

Run three matched rounds per size on the same available GEEKOM host, one path at a time. Freeze a randomized order within each round and record host load, software, storage and actual concurrency. Give each path the same ceiling of 15 workers, one numerical thread per worker, and the same memory and time limits. Keep supported native parallelism within that budget. Use fresh working directories and no saved fits, compiled study kernels, pair results or checkpoints. Record filesystem cache conditions. Report resumptions separately.

* Start from verified local public files. Time shared extraction, harmonization and cohort preparation once per size and round. Log prior downloads and one-time installation separately. Measure each path from opening the common prepared inputs through writing its checked output. Report both this duration and the total including one copy of preparation. Keep research-only replay and validation costs separate.
* Use a monotonic clock for elapsed seconds and sum user and system CPU seconds across the entire process tree. Measure peak concurrent memory, peak temporary storage, retained bytes and transfers. Keep one total and nonoverlapping stage records in [resources.tsv](templates/resources.tsv). Use the whole-job peaks. Record failures, partial counts and the limiting resource. A failed or interrupted job cannot establish completed throughput.
* Compare identifiers, dispositions, intervals and votes on referred pairs against the corresponding exhaustive evidence for that same roster. Verify native calls and trigger sets against the respective routing stages. Report mismatches and withhold speed claims for nonequivalent implementations. Summarize paired times and ratios by size with medians and ranges. Keep all rounds visible.

## Recovery for the effort

Report people per elapsed hour including preparation. For the timed search alone, report possible pairs, scored pairs and distinct pairs tested for segments per elapsed second, with inapplicable stages marked `NA`. Show preparation time and peak resource use beside the rates. At 5, 15 and 30 minutes including preparation, report the largest measured panel completed in all three rounds and its recovery count. These are reporting intervals within the approved resource limits. Avoid extrapolation beyond measured sizes.

Calculate recoveries per CPU-hour as `3,600 × distinct recovered controls / total CPU seconds`, including preparation once. Keep simulated pedigree truth, documented controls and unlisted leads separate. Show the control denominator, withheld pairs, alerts, review slots and simulated false alerts wherever available. Compare like endpoints within a size. A speed gain accompanied by more missed controls or more false alerts is a trade-off.

For ordinary to wider and wider to exhaustive, report the additional and lost controls by pair, extra unlisted leads, and the paired change in elapsed and CPU hours. Divide net additional recoveries by positive extra hours for each clock separately. This estimates the cost of choosing a broader search from the outset. For actual later investigations, use the measured additional work from the saved starting point, including unsuccessful checks. Count an independently validated new relationship only after the [evidence requirements](DESIGN.md#public-test-population-and-controls) are met. Until then report lead yield separately. Report raw differences when a time increment is zero or negative. A missing investigation or empty denominator has no estimated rate.

## Investigator effort

Use the [action log](templates/actions.tsv) and [effort records](templates/effort.tsv) to distinguish routine execution, discretionary decisions, corrections and requests for human assistance. Count one intervention per distinct decision or correction, linking retries to that event. Report commands and tool calls separately. Record active time, waiting and any metered cost for each actor. Avoid counting the same time interval twice for one actor. Keep unobserved costs unknown.

For the fixed and discretionary lists show controls gained and displaced at the same review capacity. Report human and agent interventions and active minutes separately per reviewed pair, per documented recovery and per independently validated discovery when available. Include effort on dead ends and failed attempts. Divide net additional recoveries by additional review hours where positive. Keep setup and rule development visible separately from repeated operation. The [agent test](AGENT_TEST.md) determines whether the work followed the procedure.
