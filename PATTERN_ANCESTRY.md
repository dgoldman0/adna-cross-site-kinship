# What can changing genetic patterns tell us about population history?

**Multilocus patterns help recover population information. In our ancient samples, scoring the patterns separately has added little to what we can learn from individual allele frequencies.**

The Genetic Pattern Atlas [followed 929 pairs of local patterns worldwide](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/MODULARITY_FATE.md). Each pair lay on one chromosome. Genetic distance and early carrier frequencies explained 9.7% of the variation in the strength of these associations in later families. Including the strength of each pair's earlier association raised that figure to 59.1%.

What we can learn from those associations depends on what we want to predict. In the [Atlas recognition tests](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/RECOGNITION.md), using nearby rare markers to predict a hidden allele reduced mean squared error by 15.7% compared with using its reference frequency alone. For regional classification, the constituent markers scored individually outperformed reconstructed local combinations in all 12 comparisons, averaging performance across chromosomes.

**Imputation already uses associations among nearby markers.** It estimates missing alleles by matching a person's observed alleles to combinations on reference chromosomes. Some of the gain from scoring imputed frequencies may therefore come from multilocus patterns. [Study 83](83_imputed_regional_affinity/README.md) measured the overall gain in regional agreement, leaving the size of that contribution uncertain.

We used four chromosomes to ask which of two later groups was genetically closer to each earlier group. At the same 4,155 common markers, the recorded alleles gave the same answer as the other 18 chromosomes in 91 of 147 comparisons. Imputed frequencies agreed in 109 or 112, depending on the reference donors. Both gains survived every single chromosome and region omission. The seven European areas contributed 16 people per period from separate family components. This measures regional affinity between periods whose median dates were about 1,460 years apart. The underlying movements of people remain unknown.

[Replacing 312 of 800 donors](83_imputed_regional_affinity/figures/regions.html) reversed five of the same-site frequency choices and 35 choices based on short linked pairs alone. Across all 5,753 common endpoints, adding pairs to the frequency model improved agreement by one or seven comparisons. The gain depended on which regions and chromosomes we included. With European donors, shuffling alleles among people within each group before imputation produced the same one-comparison gain.

At [1,198 rare markers](83_imputed_regional_affinity/outputs/frequency_bands.tsv), the same shuffle preserved each group's allele frequencies at every site, yet agreement after imputation fell from 99 to 80 comparisons with European donors and from 96 to 79 after replacement. Observed rare frequencies alone gave 101 agreements.

In an [exploratory test](83_imputed_regional_affinity/outputs/mixed.tsv), we added those observed rare frequencies to imputed frequencies at all 5,764 common markers. Agreement rose **from 110 to 114 of 147 comparisons with European donors and from 106 to 111 after replacement**. Omitting chromosome 22 erased the first gain and reversed the second.

Keep a comparison with the observed alleles and check particular links under a second reference panel. The smaller check using original sequencing-based imputations for 16 later people did not reproduce the frequency gain.

**In simulations, short, linked marker pairs can help identify regional connections when the data preserve which alleles occur on the same chromosome copy.** In [Study 82](82_linked_pattern_affinity/README.md), we simulated 200 generations with different families accounting for the earlier and later connections. With complete chromosome copies from eight people per community, adding linked measurements increased recovery from 76.4% to 91.8%. A fresh experiment reproduced the advantage, from 72.7% to 89.8%. Fixed pairs alone reached 88.5%. Following changes in larger groups added little to the fixed combinations.

The primary test used sparse observations over 100 generations. At each marker we sampled one of a person's two copies independently. Linked measurements recovered 188 of 1,536 true corridors and individual markers recovered 193. For data like these, retain individual markers as the baseline. [The tests of phase and coverage](82_linked_pattern_affinity/figures/phase.html) identify a reason to validate short pairs in ancient samples with reliable phase. The ancient test above used one allele per available site for imputation. The value of phase inferred from full sequencing reads in both periods remains open.

**Regional ancestry can connect a middle community to two other populations even when different families account for each connection.** In [Study 81](81_mesoscale_pattern_affinity/README.md), we simulated networks across 40, 100 and 200 generations. In the main 100-generation comparison we knew which middle communities had two connections. Using sparse DNA from eight people per community, we ranked the correct pair of regional partners first in 93.1% of those comparisons. The same local measurements without cross-chromosome associations gave 93.0%.

When we searched all 64 possible corridors per network and allowed the model to abstain, it accepted only 131 of 1,536 real corridors and one false one. The comparison without the associations recovered 139 and also called one false corridor. The low recovery makes a missing connection weak evidence against regional affinity. [Explore how sampling, regional history and time affect recovery](81_mesoscale_pattern_affinity/figures/affinity.html).

**Ancestry transmitted through a particular series of families requires additional evidence.** [Study 78](78_ancestry_through_turnover/README.md) kept the early and intermediate samples the same and changed which families went on to have children in the final community. The early population supplied a median 5.91% of the final population's mapped autosomal DNA in one history and none in the other. Overlapping patterns reached their peaks in order in 62 of 512 continuous histories and 74 of 512 interruptions. Their order alone could not establish descent.

These experiments leave open whether a regional association follows successive partners during an actual change of pattern membership. In [an artificial test](81_mesoscale_pattern_affinity/README.md#what-complete-pattern-turnover-could-reveal), imposing such associations at identical frequencies made the change informative. All 25 local states in Study 81 were only partially represented, and no sequence of three definitions remained intact after the exclusions for deep ancestry and structural variation. No historical corridor has been established by these tests.

## Evidence by study

| Question | Result | Limit on interpretation |
|---|---|---|
| [77 · Does a nested group improve ancestry prediction?](77_nested_pattern_ancestry/README.md) | In 115 discovery samples, the quartet on 5, 6, 7 and 12 ranked 1,630th among 1,820 quartets. It increased prediction error by 1.53% compared with individual alleles and their coverage. | The ancestry measurement on six other chromosomes was noisy. The 46 reserved people gave insufficient power for confirmation. |
| [78 · Can we follow ancestry through changing groups?](78_ancestry_through_turnover/README.md) | Forced to choose, the model picked the community involved in both contacts 496 times with a continuous route and 503 times without one. The strongest conventional method recovered 23 of 512 real routes when allowed to abstain. | These are simulations with eight people per community and 20 generations per step. Even a known division of the intermediate families gave little help in a separate test. |
| [79 · Which parent connects a grandparent to a child?](79_pedigree_path_validation/README.md) | Genome-wide sharing identified the parent in 468 of 512 simulated families. Adding the grouped score to a combination of ordinary predictors changed 415 correct choices to 414. | The 56 eligible recorded paths came from just six independent family groups. We left the historical ranking closed. |
| [80 · Where can we compare ancient routes?](80_ancient_population_paths/README.md) | None of the 248 original endpoint pairs had two qualifying intermediates. Shifting the calendar by 250 years gave 207 possible comparisons, all sensitive to the family exclusions. | No historical route was scored. The sample limits leave contact unresolved. |
| [81 · Do changing groups recover regional networks?](81_mesoscale_pattern_affinity/README.md) | With different settlements accounting for the two connections, the model accepted 8.5% of real corridors. Where the same settlement continued into the last population it accepted 67.8%. | Continuing the settlement also strengthened the later connection. Neither comparison established a useful gain from grouping the chromosomes. |
| [82 · Do linked sites distinguish regional partners?](82_linked_pattern_affinity/README.md) | In the fresh 200-generation test with complete phase, short separations between blocks gave 1,377 correct corridors and long separations gave 1,226, using the same markers. | Only 54 of 449 regional Atlas clusters had at least two usable variable sites. The advantage in the larger matched panel does not establish the value of those specific haplotypes. |
| [83 · How much does the imputation panel matter?](83_imputed_regional_affinity/README.md) | At shared sites, imputed frequencies reproduced 109 or 112 of 147 regional comparisons, up from 91. Five choices changed with the reference donors. | The groups share ancestry and the same people appear in multiple comparisons. The 18 other chromosomes supply a reproducibility check. |

[Methods, design changes and reproduction instructions](PATTERN_METHODS.md)

## A worked example from the Atlas

The [frozen history graph](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/HISTORY.md) contains these three definitions. Each number below stands for one **specific local allele pattern** on that chromosome. The letters label the definitions assigned to the earlier, intermediate and later communities in the example. The definitions themselves carry no dates.

| Atlas definition | Members unique to A | Shared by A and B | Shared by B and C | Members unique to C |
|---|---|---|---|---|
| A · `hpat_ea2a85531a56` | 1, 2, 3, 9 | **5, 6**, 15, 18 | | |
| B · `hpat_0772317e2271` | | **5, 6**, 15, 18 | 4, **7, 12**, 14 | |
| C · `hpat_f6be7255ca5a` | | | 4, **7, 12**, 14 | 10, 11, 13, 16 |

The two ends have no chromosomes in common. The middle contains the four states on 5, 6, 7 and 12 that [predicted one another in the Atlas](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/IDENTITY_HORIZON.md). To argue that the same families transmitted ancestry along this route, we would need evidence for both sides in those families. For regional affinity, different families can supply the two connections. The distinction matters whenever people buried at one place came from several settlements.

**The same endpoints admit a second middle group.** The twelve-member definition `hpat_feaae48bdd12` adds 1 and 9 on the A side and 10 and 16 on the C side. An [earlier Atlas study](#atlas-evidence) divided the sixteen-member pattern into groups of seven and nine. The eight-member middle group contains seven of those nine states. Of the four additions, the states on 9 and 16 supply the missing two. We [compared two equal additions](80_ancient_population_paths/DESIGN.md#two-middle-groups-for-the-same-endpoints) to the original eight. We predicted a gain for 9 and 16 over 1 and 10. Both variants recovered 13 of the 512 continuous routes and made eight false calls in the interruptions.

A [design inventory](80_ancient_population_paths/DESIGN.md) found 24 triples with disjoint endpoint chromosomes under a fixed half-overlap rule in the worldwide definitions. They share seven middle definitions and all 24 involve the same states on 5 and 6. Only ten include all four highlighted states in the middle. These counts measure opportunities to pose the question. No family, place, chronology or path of descent has been established by this inventory.

## Atlas evidence

The [early partition of the sixteen-member group](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/MODULARITY_FATE.md) kept the four states together in a group of nine on chromosomes 4, 5, 6, 7, 9, 12, 14, 16 and 18. Support for that grouping weakened after adjustment for broad ancestry. That partition motivated the comparison of equal additions. The [replacement tests](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/IDENTITY_HORIZON.md) found that after ancestry adjustment, using the other three members reduced prediction error by 2.21% on average for the quartet. The sixteen-member group's error rose by 0.14%. Neither number measures accuracy in identifying a population.

The [earlier community simulations](76_community_pattern_persistence/README.md) found that genome-wide ancestry generally detected the opening of isolated communities more readily than joint carriage of three modern four-member patterns. The population studies therefore measured the extra information supplied by the grouping about outcomes outside the pattern.

The [Atlas turnover simulation](https://github.com/dgoldman0/genetic-pattern-atlas/blob/662a5f9368008a9f330651ac6815609f97a5ce1f/audits/IDENTITY_HORIZON.md#module-i2-simulated-ship-of-theseus-turnover-versus-false-bridge-phase-boundary) supplied the successive groups. With exact carriers and a 50% overlap threshold, the five-period search linked 120 of 128 histories changing three of six members per step. It also linked 114 of 128 histories in which a separate group shared three members. At ancient coverage it linked zero of the 128 turnover histories. The simulated sequence cycled back to its initial membership. Complete replacement occurred midway. Study 78 kept the endpoint definitions disjoint and recorded which families actually contributed DNA.

## Common protocol

The following requirements describe the original design of Studies 77–80. [Study 81](81_mesoscale_pattern_affinity/DESIGN.md) defines a separate regional target and simulation protocol. Each study records its execution decisions in its design file. The [methods](PATTERN_METHODS.md) distinguish completed checks from the conditions for historical inference. The five-percentage-point criterion in Studies 78 and 79 asks for at least one additional correct choice per 20 cases at matched false-call limits. Before scoring, record each design revision, executable code, source versions, random seeds, comparison list and exclusion rules. Record amendments against the evidence already inspected.

In [Study 72](72_ancient_migration_links/README.md) only 317 of 1,400 proposed comparisons remained after family and site exclusions. The smallest comparison group never exceeded eight independent components. Study 80 uses a new sampling design and must count its own opportunities. Keep Study 72's unexamined directional tests closed. No study here assigns a new kinship link or changes the registry.

### Inputs and roles

Use the public [Genetic Networks release](https://github.com/dgoldman0/genetic-networks/blob/67aeb971aad08015b16d2f9805262ae4a5f5bed5/GENOTYPES.md), including the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) and the other sources listed in the release. Verify the complete 45-panel bundle by explicit identifier, the Atlas store and every derived input before use. [Study 76's input ledger](76_community_pattern_persistence/outputs/inputs.tsv) identifies the public phased donor files and ancestral marker grid. Preserve that study's earlier code and data binding.

| Input | Source commit or SHA-256 |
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
