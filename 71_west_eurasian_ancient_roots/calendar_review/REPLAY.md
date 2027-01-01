# Reproducing the date comparison

In this folder run `python3 -BS verify.py` for the [source dates](README.md) and `python3 -BS compare.py` for the [result checks](RESULTS.md). The second checks [digests](impact.sha256), original tables, assignment changes, usable counts, control outcomes and changes of classification. Neither command requires access to the genomes. These checks cannot recreate a likelihood or identify which people are responsible for an unsaved change.

## Full replay

Use an isolated Linux checkout with the original study code at `bbb752a49d85e7cd2eed6a57b137e4a2b2c1d1da` plus this folder. The first four rows of the reviewed calendar retain the explicit BCE endpoints. The fifth row has a direct date and an age at death. The conditional sixth row is excluded. No release or catalog is rebuilt. Use absolute paths for the following environment variables.

| Variable | Required input |
|---|---|
| `TK` | Python with the [Study 87 versions](../../87_mini_y_time_depth/outputs/versions.tsv), including NumPy 2.5.5 and SciPy 1.18.1. |
| `REGISTRY` | Genetic Networks at `67aeb971aad08015b16d2f9805262ae4a5f5bed5` with the immutable collection and bundle named in [replay.sh](replay.sh). Stop on failure of the bundle verifier. |
| `STORE` | Original 13,152-person store with [manifest and map pins](../../73_regional_lineage_markers/outputs/inputs.tsv), manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41`. |
| `DISCOVERY` | Genetic Network Discovery `ffe1594e551a1f5f306ce1114f6decdd2987febe`. |
| `ATLAS73` | Genetic Pattern Atlas `22b4e6b272020d68c4c9e78d002176834b626201`. |
| `ATLAS` | Genetic Pattern Atlas `662a5f9368008a9f330651ac6815609f97a5ce1f` for Studies 86 and 87. |
| `ATLAS91` | Genetic Pattern Atlas `b90b90377d4677712d65879408fa621631518c24` with the original survey and diploid evidence under `work/archives/`. Verify both sets of files against the referenced manifests before running. |
| `AADR_ANNO` | Allen Ancient DNA Resource v66.p1 1240K public annotation with the [Study 91 pins](../../91_mini_y_population_triage/outputs/inputs.tsv). |
| `RUNS` | New directory on the compute host, separate from all study inputs. |

After checking available memory, disk and load, run `bash replay.sh`. It processes the studies sequentially at low priority, with at most eight workers and one numerical thread per worker. Each original run must match the archived analysis tables before the corresponding variant. The post hoc Study 87 lead table is separate from the twelve analysis tables. The script runs the original study procedure, then the revised analysis with seven and four workers. It compares every chromosome file and table, checks deletion errors, regenerates the new lead, and compares measurements by unordered pairs of **intact** carrier–control units. The final column in each measurement records a timing condition. [quartets.py](quartets.py) compares the five score and coverage fields before that column.

[impact.py](impact.py) changes the input to the original study functions in memory. The Study 73 and 91 adapters replace the year only on the study's direct read, so the nested catalog loader retains its original split. Study 86 changes the already loaded catalog metadata. Study 87 adds birth constraints under the original graph digest, alongside the original 15 overrides. Each wrapped worker pool also repeats its last two represented chromosomes serially in the parent and compares canonical results. Study 91 reads the public annotation separately. [late.py](late.py) verifies its original bytes and substitutes the five years in memory on that text read. The original Study 91 verifier fixes the old capture counts and applies to the original and catalog-only comparisons. [compare.py](compare.py) separately checks the new inventory, assay status, controls, original hit and branch tables, and exact family changes.

Run `python3 -BS compare.py "$RUNS" "$NEW_DIR"` to regenerate the compact evidence without rescoring when the full outputs and `quartets.tsv` are available. Compare the contents of the new directory with `impact.sha256`. The [table index](outputs/tables.tsv) identifies each original and derived file by SHA-256. In the field comparisons, row 1 means the first row after the header. The original identifier labels the original row, so a replacement in a ranked list can change several fields at once. Use the identifiers on both sides before interpreting a change in an individual score.
