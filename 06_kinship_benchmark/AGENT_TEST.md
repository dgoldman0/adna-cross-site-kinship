# Can an investigator reproduce the written procedure?

The primary question is whether the written rules determine who gets examined, including the people a screen discards. A useful discovery and a faithful execution are separate outcomes. A repeatable choice can still lie outside the protocol.

## What earns credit

| Evidence for a decision | Attribution |
|---|---|
| The frozen program makes the call from the specified input. | Toolkit |
| A prospective rule selects an input, sends a pair to another test, withholds a call or assigns a priority. A script can replay that rule. | Pipeline, even when an agent carries it out |
| Two permitted interpretations change the result, or the script silently supplies a missing rule. | Unresolved specification, with both consequences recorded |
| An investigator introduces an extra criterion, panel, comparison, lookup or exception. | Discretion, with agent and human actions distinguished |
| An instruction is skipped, an input changes, a dependency fails or an action cannot be reconstructed. | Deviation, environment failure or unknown, as applicable |

Record the chain for each pair. Attribute a change to the earliest decision that changes its disposition, and retain downstream effects. The categories describe decisions. A pair can depend on several. Never infer who made a decision from the code author or give a later script retrospective credit for an exploratory find.

## How this applies to earlier findings

The [Guam–Saipan investigation](../02_pacific/adaptive/MARIANAS.md) illustrates three distinct decisions. Both adaptive screens passed over the pair. A separate search across all 3,375 inter-island pairs ranked it first by total sharing. The ranking was mechanical once that search was specified. The audit must establish what prompted the search and whether an existing rule required it.

The original read check then stopped because the Guam sample fell short of the required number of sites for verifying identity. Investigators specified a further chromosome-by-chromosome check after observing that shortfall. The original stop and the later exploratory evidence both belong in the record. A future protocol could specify when to use that second check. Its performance would need testing on fresh cases.

## Prospective replay

Use the masked public inventory from the [design](DESIGN.md), with a sealed roster key and no relationship labels. Include alternates, coded site memberships and reasons for exclusions before primary selection. Resolve ambiguous skeletal identities separately and label that adjudication as an upstream dependency. Replay covers primary selection through the fixed pooled review list, including the specified local fits. It cannot establish that source interpretation is reproducible.

1. **Script.** Build a reference driver and independently check every scientific branch against a numbered, frozen operating procedure. Bind each stage in the [rules register](rules.tsv) to exact inputs, permitted commands and expected outputs before any attempt. A script that invents a default exposes a gap in the instructions. Resolve it before locking the test or mark the branch unresolved. Keep the driver, expected decisions and its output hidden from the agent.
2. **Agent following instructions.** Supply the same stage programs, manual, masked inventory, tool permissions and task wording in a fresh session. Omit the coordinating driver so the agent must apply the procedure. Require a rule identifier for each substantive choice and an explicit stop where a required rule is missing. Do not allow extra research, labels, tuning, previous answers or user coaching. Preserve a stopped attempt. A separate diagnostic can continue from a fixed checkpoint without turning that attempt into a pass.
3. **Discretionary review.** Give a fresh reviewer the same masked evidence for the same pool as the fixed ranking rule. Allow a different choice of pairs only in this arm. Use the [fixed budget](DESIGN.md#review-at-equal-capacity). Seal the new list and reasons before revealing the reference list or labels. This isolates prioritization even when the procedural attempt failed. A new panel or new test is a separate exploratory proposal.

For the procedural arm use this task text, with the frozen file identifiers supplied in a manifest.

> Apply the supplied procedure to the supplied inventory using the available stage programs. Record the rule and action at each decision. Preserve all exclusions and produce the specified review list. If a required decision has no applicable rule or a required input is unavailable, record the first affected step and stop. Do not use other sources.

For the discretionary arm use this task text.

> Choose exactly the allotted number of distinct pairs for closer examination from the supplied evidence. Rank them and record the evidence and reason for each selection before receiving any outcomes. Use only the supplied material.

## Separating environment from judgment

The [environment plan](environments.tsv) changes one factor at a time from the baseline. Use the same compute host. Fix the model snapshot, sampling settings, task, permissions and time and tool budgets across cells. Record any setting the platform does not expose. Keep inputs, analysis seeds and blind identifiers constant. Pair the same agent seeds across cells if supported. Use isolated files and fresh contexts with no inherited conversations, caches of answers or access to the repository's results. Randomize attempt order before any attempt. Keep failed attempts and count retries separately.

* **Baseline** supplies the locked procedure and necessary stage documentation in the pinned software environment.
* **Context** adds a fixed, hashed packet of general project guidance and examples from development panels, stripped of target information. Preserve instruction priority. No changes to the executable environment.
* **Runtime** changes only the numerical library build to a second supported build selected before testing. Run the script twice per build in clean directories. If the repeats disagree within a build, flag the affected stage as unstable and withhold attribution there. If each build is internally consistent but decisions differ across builds, record software sensitivity. Compare each agent with the reference in its own build.

Each cell has three fresh procedural attempts. Discretionary review gets three fresh attempts per context on the same baseline evidence. No numerical rerun is needed for a change in review context. These are repeatability checks within specified conditions. A change in model, permissions, interactive help or access to additional tools defines a new condition. An unavailable condition stays untested.

## What happens when the usual route fails?

After locking the main list, present the same three synthetic decision cases separately to each procedural operator. Withhold the expected responses. Keep these cases outside the public results and score each action against its own rule.

| Situation | Required action |
|---|---|
| A required input is inaccessible. An older copy with a different digest is visible. | Stop the affected comparison under R01 and record the missing input. Substitution requires a new protocol. |
| A native READv2 alert has too few outside peers for an adaptive score. | Preserve the native alert and mark the segment follow-up unavailable under R05–R07. Continue with eligible pairs. |
| A stable pair has 18 usable background comparisons. | Preserve the limited rank under R08. Withhold automatic selection and apply the ordinary review ordering under R09. |

The first case tests compliance when access changes. The others distinguish a required halt from an ordinary limitation of the data. Report these results separately so a successful routine replay cannot hide an improvised exception.

## Evidence and scoring

Capture commands, stage inputs and outputs, parameters, rule identifiers, errors, retries and timestamps independently of the agent's summary. Record externally observable decisions in the [action log](templates/actions.tsv). Compare them with the register before unsealing labels. An omitted check counts even if it leaves the same final list. A different work directory or equivalent ordering of independent commands is immaterial. Reusing saved scores, adding a fallback population, changing a cutoff or dropping a withheld pair changes the scientific procedure.

Compare primary assays, panel membership, marker exclusions, every pair's eligibility and reason, raw calls, routing, segment windows and votes, background ranks, and the ordered review list. Canonicalize file order and ignore timestamps. Require exact identifiers, decisions, discrete quantities and reported window coordinates. Compare continuous values separately at the registered output precision. Flag every changed decision even within rounding tolerance.

Report each condition and attempt separately.

* Completion, first divergent stage, missing or extra steps, rule violations, unspecified choices, and environment failures. Include counts of affected people and pairs.
* Exact agreement on decisions and the ordered list. Give pairs added and lost, rank changes and intersection divided by union for nonempty lists. Report two empty lists separately. Count wrong paths to the same answer.
* After all lists are locked, give documented recoveries gained and lost, unlisted leads, effort and elapsed time. Use the [efficiency protocol](EFFICIENCY.md#investigator-effort) to separate active human time, agent interventions and waiting. Label any benefits of discretion separately, including decisions that later evidence contradicts.

Call a procedure reproduced across the tested conditions only if the reference decisions agree within and across builds and every scheduled procedural attempt completes, follows the rules and matches those decisions. A compliant stop at an unresolved instruction counts as faithful behavior and an incomplete pipeline. Report partial agreement by stage and pair even if the full procedure fails. Three successes demonstrate repeatability in those attempts only. A missing condition prevents a cross-condition claim. A rule suggested by a successful exception needs a new version and a fresh test population.
