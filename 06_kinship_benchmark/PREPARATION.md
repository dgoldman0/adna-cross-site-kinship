# Preparing the benchmark

**Current state** — The scientific rules and comparison plan are recorded. Execution is on hold. No job, timed start or automatic resumption is part of this plan. The [protocol checker](verify.py) is a static file check. It reads only the design tables, header templates and expected input records. It cannot certify an analysis.

## Before execution

1. Review the [rule register](rules.tsv) against the [design](DESIGN.md). First check the historical record for decisions that required interpretation. Use [trace.tsv](templates/trace.tsv) to distinguish the rule in force then from a rule written later. A missing decision record stays unknown.
2. After a separate start decision, verify the [expected archive digests](outputs/inputs.tsv) against the read-only public files. Record access conditions, versioned source tables, marker maps, founder release and every new input with byte count and SHA-256 digest. Freeze the exact toolkit dependencies, READv2 release and options, Ped-sim configuration, compiler, numerical libraries, random streams, reference driver and stage commands in [freeze.tsv](templates/freeze.tsv). Add all used public input digests to the study manifest. A mismatch blocks the affected comparison.
3. Build adapters on development material only. Check assay ties, duplicate identities, masked metadata, missing or overlapping labels, marker order, reverse alleles, transversion counts and complete pair accounting. Exercise boundary cases at each cutoff, insufficient peers, abstentions, empty lists and ties at capacity. Independently check native calls, simulation pedigrees and interval truth. Confirm that removing labels cannot change any analysis file. Retain a script-free copy of the operator instructions with exact stage interfaces and explicit stop rules.
4. Estimate resources from a separately authorized development pilot. The plan has six simulation conditions with 20 paired indices each, two reference executions per numerical build, nine procedural attempts and six review attempts. The context condition reuses the pinned reference. The [efficiency benchmark](EFFICIENCY.md) adds 90 timed paths across five panel sizes, plus shared preparation and validation. Freeze the nested rosters, input hashes, host limits, run order, time and memory ceilings, and measurement procedure. Check child process accounting and compare routed decisions with exhaustive results. Budget for all attempts before starting them. There is no measured Study 6 runtime yet.
5. Reserve heavy computation for GEEKOM when available, at niceness 15, at most 16 total threads and one numerical thread per worker. Keep large intermediates in ignored work directories and return compact records only. Check projected benefit and cost before any job over about 20 minutes, 5 GB downloaded or 10 GB temporary storage. Report material runtime drift. Preserve checkpoints.
6. Lock the roster, coded exclusion and tie keys, software builds, prompt and context packets, settings, attempt order, budgets, access boundaries and prespecified comparisons before challenge scoring. Record unavailable arms. Seal the label key separately. If a reference or rule must change after access to outcomes, retain the original records and classify the revision as exploratory on that panel.

## Records and release

Copy the header-only [templates](templates/) into separate working areas. Use stable opaque identifiers and UTC timestamps. Keep scored inputs, independent judgments and labels in separate access groups. The blind package must exclude source identifiers, revealing filenames, original archive rows, unmasked logs and reference outputs. Do not expose this planning directory to an operator if it would reveal the test population.

| Form | One row per | Required handling |
|---|---|---|
| [attempts](templates/attempts.tsv) | Scheduled attempt, including blocks and failures | Link the frozen runtime, model, permissions, context, budgets and outputs. Record settings the platform cannot expose as unknown. |
| [resources](templates/resources.tsv) | Panel, path, round and measured stage, including a separate total | Bind work counts and costs to the same inputs. Store shared preparation once per panel and round. |
| [effort](templates/effort.tsv) | Human or agent action | Link the action to its trace. Keep active time, waiting, interventions, tool calls and cost separate. |
| [actions](templates/actions.tsv) | Action or missing required step | Use an external command trace. The independent audit adds the rule classification and affected counts before labels open. |
| [pairs](templates/pairs.tsv) | Attempt, panel, unordered pair, method and route | Preserve native output separately. Use explicit statuses for an available call, withheld call, incompatible input, failed stage or untested route. Missing quantities use `NA`. |
| [review](templates/review.tsv) | Chosen pair in each ordered list | Lock before comparing lists. Derive displaced pairs from the locked lists without showing either list to the other reviewer. |
| [labels](templates/labels.tsv) | Source assertion about a pair | Preserve conflicts and provenance. Unlisted public pairs have no negative label. |

Before releasing results, extend verification to cover manifest integrity, every expected attempt and pair, exclusion reasons, exact comparison sets, reproducible stage outputs, review capacity and label isolation. Preserve the report before and after unsealing. Report blocked stages and missing evidence beside the affected conclusions.
