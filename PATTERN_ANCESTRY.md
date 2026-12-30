# What can changing genetic patterns tell us about population history?

**Proposed Studies 77–80.** The immediate test is whether evidence from an intermediate community can distinguish two histories that look alike at both ends. In one, descendants of the earlier community contribute to the later one through the intermediate population. In the other, different families account for the two contacts. A list of shared markers can look identical in both histories.

A second question can be answered separately. Does the way a genetic pattern divides into smaller groups help predict ancestry at a finer scale than the frequencies of its parts? A pattern may distinguish populations even when its history cannot be followed, and a series of communities may be connected even when the endpoints share none of the original pattern. Each study compares the proposed grouping against methods that see the same markers. If the gain comes entirely from sampling the intermediate population, we learn where to seek additional samples. If the grouping itself improves the prediction, we learn which structure in the Atlas to preserve for population analysis.

## A worked example from the Atlas

The [frozen history graph](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/HISTORY.md) contains these three definitions. Each number below stands for one **specific local allele pattern** on that chromosome. The letters label the definitions that we would look for in the proposed earlier, intermediate and later communities. The definitions themselves carry no dates.

| Atlas definition | Members unique to A | Shared by A and B | Shared by B and C | Members unique to C |
|---|---|---|---|---|
| A · `hpat_ea2a85531a56` | 1, 2, 3, 9 | **5, 6**, 15, 18 | | |
| B · `hpat_0772317e2271` | | **5, 6**, 15, 18 | 4, **7, 12**, 14 | |
| C · `hpat_f6be7255ca5a` | | | 4, **7, 12**, 14 | 10, 11, 13, 16 |

The two ends have no chromosomes in common. The middle contains the four states on 5, 6, 7 and 12 that [predicted one another in the Atlas](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/IDENTITY_HORIZON.md). A useful observation would be evidence for **both sides in the same intermediate families**, together with independent evidence of connection to the earlier and later groups. Two sets of families buried at the same place could produce both site averages without ever mixing.

**The same endpoints admit a second middle group.** The twelve-member definition `hpat_feaae48bdd12` adds 1 and 9 on the A side and 10 and 16 on the C side. An [earlier Atlas study](#atlas-evidence) divided the sixteen-member pattern into groups of seven and nine. The eight-member middle group contains seven of those nine states. Of the four additions, the states on 9 and 16 supply the missing two. We can now [compare two equal additions](80_ancient_population_paths/DESIGN.md#two-middle-groups-for-the-same-endpoints) to the original eight. Our prediction is that adding 9 and 16 will identify the connecting population more accurately than adding 1 and 10.

A [design inventory](80_ancient_population_paths/DESIGN.md) found 24 triples with disjoint endpoint chromosomes under a fixed half-overlap rule in the worldwide definitions. They share seven middle definitions and all 24 involve the same states on 5 and 6. Only ten include all four highlighted states in the middle. These counts measure opportunities to pose the question. No family, place, chronology or path of descent has been established by this inventory.

## Which result would change the project?

| Question and proposed study | Evidence that would matter | Decision |
|---|---|---|
| [77 · Ancestry resolution](77_nested_pattern_ancestry/DESIGN.md) | On unseen sites, nested groups improve prediction of genetic affinity on chromosomes withheld from the predictors. | Use only the scales and groups with incremental value. |
| [78 · Population continuity through turnover](78_ancestry_through_turnover/DESIGN.md) | In simulated populations with recorded parentage, the method recognizes genuine connections and rejects convincing alternatives at ancient coverage. | Establish whether a historical search has enough power and specificity. |
| [79 · Known family paths](79_pedigree_path_validation/DESIGN.md) | With the connecting parent's identity hidden, a pattern helps choose between two parents who both contributed to the child. | Establish what family evidence can verify at short intervals. |
| [80 · Historical population paths](80_ancient_population_paths/DESIGN.md) | A proposed intermediate population predicts independent observations better than competing routes and a comparison using the same evidence without pattern structure. | Report the supported interval, alternatives and limits on direction. |

**Start with Study 78.** The [Atlas turnover simulation](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/IDENTITY_HORIZON.md#module-i2-simulated-ship-of-theseus-turnover-versus-false-bridge-phase-boundary) supplied the successive groups. With exact carriers and a 50% overlap threshold, the five-period search linked 120 of 128 histories changing three of six members per step. It also linked 114 of 128 histories in which a separate group shared three members. At ancient coverage it linked **zero** of those 128 turnover histories. The simulated sequence cycled back to its initial membership. Complete replacement occurred midway. Study 78 keeps the endpoints disjoint and records which families actually contributed DNA.

Study 77 can proceed independently. Its primary test reserves six other chromosomes to measure ancestry. A separate simulation asks whether the smaller group helps distinguish recent from older contact at comparable ancestry proportions.

Study 79 can test the family mechanism even if long paths prove unresolvable. Study 80 starts with a count of usable observations. Historical comparisons require successful calibration in Study 78 for the exact method and sampling conditions. An ancestry feature from Study 77 or a family score from Study 79 enters a historical comparison only if that study supports its use and the full combination also passes Study 78. Conventional ancestry and kinship remain available for comparison throughout.

## Atlas evidence

The [early partition of the sixteen-member group](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/MODULARITY_FATE.md) kept the four states together in a group of nine on chromosomes 4, 5, 6, 7, 9, 12, 14, 16 and 18. Support for that grouping weakened after adjustment for broad ancestry. We use it to make a prediction about population affinity. The [replacement tests](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/IDENTITY_HORIZON.md) found that after ancestry adjustment, using the other three members reduced prediction error by 2.21% on average for the quartet. The sixteen-member group's error rose by 0.14%. Neither number measures accuracy in identifying a population.

The [earlier community simulations](76_community_pattern_persistence/README.md) found that genome-wide ancestry generally detected the opening of isolated communities more readily than joint carriage of three modern four-member patterns. A gain on an outcome outside the pattern would give us a reason to use the grouping alongside conventional ancestry estimates.

## Common protocol

These are proposed designs. Only the definition inventory and checks of earlier records have been done for this series. The sample floors, power targets and decision thresholds are proposals. The five-percentage-point criterion in Studies 78 and 79 asks for at least one additional correct choice per 20 cases at matched false-call limits. Before scoring, record each design revision, executable code, source versions, random seeds, comparison list and exclusion rules. Record amendments against the evidence already inspected.

In [Study 72](72_ancient_migration_links/README.md) only 317 of 1,400 proposed comparisons remained after family and site exclusions. The smallest comparison group never exceeded eight independent components. Study 80 uses a new sampling design and must count its own opportunities. Keep Study 72's unexamined directional tests closed. No study here assigns a new kinship link or changes the registry.

### Inputs and roles

Use the public [Genetic Networks release](https://github.com/dgoldman0/genetic-networks/blob/67aeb971aad08015b16d2f9805262ae4a5f5bed5/GENOTYPES.md), including the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) and the other sources listed in the release. Verify the complete 45-panel bundle by explicit identifier, the Atlas store and every derived input before use. [Study 76's input ledger](76_community_pattern_persistence/outputs/inputs.tsv) identifies the public phased donor files and ancestral marker grid. Preserve that study's earlier code and data binding.

| Proposed input | Source commit or SHA-256 |
|---|---|
| Genetic Networks collection | `5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b` |
| Complete bundle, `merge_manifest.tsv` | `8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33` |
| Genetic Pattern Atlas source | `662a5f9368008a9f330651ac6815609f97a5ce1f` |
| Atlas catalog manifest | `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| Atlas history graph, `graph.json` | `d447b2b9338fa55b037248c49cf382784698de7a27bd3b0ac7bdef37413c3d1e` |
| Atlas partition experiment, `audits/modularity_fate.json` | `34215e37f6ab94adb2db577d7ac34b397a5d29658ba500c9859cf095702ab3cd` |
| Atlas identity experiment, `audits/identity_horizon.json` | `da27db9d94a9e8c9f7a21ef58cbfad6541d05b1a41b3186081a87bac513946d8` |
| Genetic Network Discovery source | `ffe1594e551a1f5f306ce1114f6decdd2987febe` |

Use `genotype_bundle.py` with `--bundle-id` and the release above. Stop on a binding, grid or identity mismatch. The Atlas supplies the fixed states, two-copy carrier model, history queries and original controls. Use Discovery for packed observations, ancestry projection, kinship and network operations. This repository owns the population comparisons. Record source accessions, checksums, map, marker lists, software versions and split assignments in each study's `outputs/inputs.tsv` and linked records.

Preserve Atlas roles. Learn from `catalog`, estimate background on `reference` and reserve `fit` for evaluation. Reconcile master, genetic and assay identities, remove holds and check skeletal replicates. Screen plausible duplicates on all 22 autosomes in both directions. Quarantine unresolved pairs at mismatch ratio ≤0.65 of the background rate, following [Study 72](72_ancient_migration_links/DESIGN.md). Unite measured links and accepted family relationships across the release before splitting. Exclude components spanning roles from evaluation. Repeat with all pedigree arms united and with disputed links omitted. Use the first eligible person in lexical master order per component for population estimates. Study 79 keeps whole pedigrees intact.

For geographic transfer, remove test sites and linked components from every new fit, including source-frequency estimation. Fixed Atlas definitions and earlier analyses have already used parts of this archive. A new comparison on the same material is an internal evaluation. Independent historical confirmation requires untouched material or a search repeated without the test sites from the outset. Overlapping studies supply dependent evidence.

### Observations and decisions

Use aligned GRCh37 markers, frozen two-copy probabilities and explicit callability masks. Keep unmeasured states missing. Require a measured marker in each of at least two component blocks for a local combination and at least two measured markers for a short template. Report how many states survive. Require replication on strand-unambiguous transversions alone, separately by assay and damage class. Apply [Study 73's structural and deep ancestry flags](73_regional_lineage_markers/README.md) wherever coordinates overlap. Require support after excluding flagged regions for any regional interpretation. Replication failure, sparse support and an eligible null result have separate entries.

For each comparison record enumerated, excluded, eligible, attempted, informative and inconclusive units. Account for every seed, cluster, site and path in the appropriate denominator. Preserve matching rules and tested sets. Use the same available observations for paired methods and calibrate abstentions to the same error limit. Repeat every selection and maximization inside controls. Require a one-sided whole-search error rate of at most 5% per study for a positive claim. Keep exploratory comparisons distinct. A missing link weighs against an explanation only after calibration at comparable coverage.

For each executed study retain compact tables, the decision and its uncertainty, a figure and an offline verifier. Repeat numerical work with a different worker count and compare raw numerical hashes and tables. Run large calculations on the project compute host at low priority within 16 total threads. Estimate machine time from a separate pilot and report measured seconds by stage. Pilot observations and seeds receive no evaluation credit.
