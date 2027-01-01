# Reproduction Guide for the Burial-Date Sensitivity Comparison

From this directory, run `python3 -BS verify.py` to check the [source burial dates](README.md) and `python3 -BS compare.py` to audit the [sensitivity outputs](RESULTS.md)—verifying [digests](impact.sha256), baseline tables, assignment shifts, usable counts, control outcomes, and classification invariants offline without requiring genotype matrices (offline checks cannot recompute likelihoods or attribute unsaved diffs to individual samples).

## Full Compute Replay

Run the full replay in an isolated Linux checkout at commit `bbb752a49d85e7cd2eed6a57b137e4a2b2c1d1da` containing this folder. Only the first five rows of `outputs/calendar.tsv` enter the replay (four explicit BCE Xingyi ranges plus `QLSZ2`'s direct date and age at death; the conditional sixth Yasynuvatka row is excluded), and neither the portable release nor the Atlas catalog is rebuilt. Export absolute paths for the following environment variables:

| Variable | Required input |
|---|---|
| `TK` | Python environment matching [Study 87 versions](../../87_mini_y_time_depth/outputs/versions.tsv) (NumPy 2.5.5, SciPy 1.18.1) |
| `REGISTRY` | `genetic-networks` at `67aeb971aad08015b16d2f9805262ae4a5f5bed5` with the immutable collection and bundle named in [replay.sh](replay.sh) (abort on bundle verification failure) |
| `STORE` | Original `13,152`-person catalog store matching [Study 73 pins](../../73_regional_lineage_markers/outputs/inputs.tsv) (manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`) |
| `DISCOVERY` | `genetic-network-discovery` at `ffe1594e551a1f5f306ce1114f6decdd2987febe` |
| `ATLAS73` | `genetic-pattern-atlas` at `22b4e6b272020d68c4c9e78d002176834b626201` |
| `ATLAS` | `genetic-pattern-atlas` at `662a5f9368008a9f330651ac6815609f97a5ce1f` (Studies 86 and 87) |
| `ATLAS91` | `genetic-pattern-atlas` at `b90b90377d4677712d65879408fa621631518c24` with archived survey and diploid evidence under `work/archives/` verified against referenced manifests |
| `AADR_ANNO` | Public `AADR v66.p1` `1240K` annotation matching [Study 91 pins](../../91_mini_y_population_triage/outputs/inputs.tsv) |
| `RUNS` | Fresh output directory on the compute host, separate from all study inputs |

After verifying memory, disk, and host load, execute `bash replay.sh`. The script runs each study sequentially at low priority (`<= 8` workers, single numerical thread per worker), confirming byte-for-byte parity on all archived baseline tables before launching revised-date replays at both seven and four workers (keeping Study 87's post hoc lead table distinct from its twelve core analysis tables). It diffs every chromosome file and table, checks deletion errors, regenerates the leading candidate, and matches four-person measurements by unordered pairs of **intact** carrier–control units—with [quartets.py](quartets.py) comparing the five score and coverage fields preceding the final timing-condition column.

Internally, [impact.py](impact.py) substitutes dates in memory without modifying source files: the Study 73 and 91 adapters alter years strictly on each study's direct read so the nested catalog loader keeps its original split; Study 86 updates in-memory catalog metadata; Study 87 appends the new birth bounds under the original graph digest alongside the existing `15` overrides; and every wrapped worker pool repeats its final two represented chromosomes serially in the parent process to confirm canonical parity. For Study 91 Module B, [late.py](late.py) verifies the original `AADR_ANNO` bytes and applies the five year substitutions in memory during text parsing, while [compare.py](compare.py) audits the updated inventory, assay statuses, controls, original hit and branch tables, and exact family changes (since Study 91's original verifier pins the unrevised capture counts).

Once `RUNS` and `quartets.tsv` exist, `python3 -BS compare.py "$RUNS" "$NEW_DIR"` regenerates the compact tables without rescoring for comparison against `impact.sha256` and the SHA-256 index in [outputs/tables.tsv](outputs/tables.tsv). In the per-field diff tables, row `1` denotes the first data row after the header and original identifiers label original rows—so a rank swap can shift several fields at once, and identifiers on both sides should be checked before interpreting any individual score change.
