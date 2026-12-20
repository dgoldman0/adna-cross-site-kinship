# Study 6 · What accounts for kinship discoveries?

**The [Swedish and Austrian recovery exercise](recovery/README.md) found that both rankings filled their first 25 slots with archive-listed relatives in each population.** In Vienna the segment check kept all 25 on the adaptive list and 18 on PLINK’s. Our ordinary detector flagged all seven pairs that failed follow-up. Each had fewer than 11,000 shared markers. Across the full panels READv2 flagged more recorded relatives and selected more pairs for review. The Swedish publication and archive differ sharply, so the report gives both control definitions.

The [first development pilot](CALIBRATION.md) measured elapsed time, CPU time and memory for the adaptive scanner and READv2 using public Americas data. In the [PLINK comparison](PLINK.md) on 256 people, 20 of the adaptive ranking's top 25 pairs passed the shared segment check, including all 12 that passed from PLINK's top 25. Subtracting the time to convert the input files left the searches 0.13 seconds apart. The Americas relationship labels remained sealed.

The full study remains on hold. The [prospective design](DESIGN.md) specifies the genetic comparisons. The [efficiency benchmark](EFFICIENCY.md) asks how quickly each method can search a larger population and how many relationships it recovers for the effort. The [agent test](AGENT_TEST.md) separates compliance with written rules from the value of extra judgment. The [preparation checklist](PREPARATION.md) lists what remains before the full comparison.

Previous studies changed several things together. Investigators compared people across sites, widened the initial filter, sometimes tested every pair for shared DNA segments and chose particular pairs for closer inspection. A relationship absent from an archive could come to light at any of those steps. This study will trace each pair through the alternatives.

| Question | What changes | What stays fixed |
|---|---|---|
| Would another detector find the same relatives? | The adaptive genome-wide screen or [READv2](https://doi.org/10.1186/s13059-024-03350-3) | People, called alleles, marker map, comparison group and available review slots |
| Which relatives would each ranking prioritize? | Regional adaptive score or [PLINK 1.9](https://doi.org/10.1186/s13742-015-0047-8) mismatch fraction | Eligible pairs, referral count and segment checks |
| Would another detector benefit from our search? | Which pairs reach the common segment check, and whether the original site boundaries constrain the search | The segment evidence for each pair within each fitted panel |
| How efficiently can we search larger cohorts? | Cohort size, detector and which pairs actually receive segment tests | Same people and calls at each size, hardware limits, timing boundaries and recovery definitions |
| What does deeper investigation add per hour? | Breadth of follow-up and discretionary review | Starting evidence, definitions of a recovery and accounting for missed pairs |
| Can an agent independently implement the procedure? | Fresh sessions, available project context and numerical software, varied separately | Written rules, inputs, stage programs and a scripted reference for each software environment |
| How much depends on investigator judgment? | Which pairs a blinded investigator promotes or sets aside | Evidence available before selection, number of slots and evaluation rules |

The planned tests use simulated families with known pedigrees and a provisional public comparison drawn from [four Avar-period cemeteries](https://doi.org/10.1038/s41586-024-07312-4). The simulation measures errors against a specified inheritance model. The cemetery comparison measures recovery of documented pairs and the number of additional leads. The archives cannot establish how many apparently unrelated pairs really are unrelated.

The [comparison matrix](comparisons.tsv) identifies the primary contrasts. The [simulation plan](simulation.tsv) sets the conditions for the first benchmark. [Blank recording forms](templates/) keep tool decisions, investigation choices and reference labels separate. The [input manifest](outputs/inputs.tsv) lists verified public files, including the [Study 5 inputs](../05_americas/continent/outputs/inputs.tsv) and corrected cohort at revision `8237f4d`.

The [offline checker](verify.py) verifies the plan, pilot roster selection, compact measurement records and [recovery exports](recovery/verify.py). The compute-host audits check [READv2 calls](audit_calibration.py), [PLINK distances and rankings](audit_plink.py) and segment outcomes against the original measurements. The simulations, timing rounds, Hungarian test and agent comparisons remain prospective.
