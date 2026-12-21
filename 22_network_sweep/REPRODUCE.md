# Reproducing the merged sweep

Run from this directory with Python 3.11 or later. The compact regression
check uses the standard library and the tracked studies in this repository.

```sh
python3 -B verify.py
```

The checks cover the study input hashes, identity and date holds, positive
and negative controls, pair and participant counts, three-panel comparisons
and offline explorer data. They also reconstruct the two graphs from the
pair ledger and independently count the shortest paths between people.

## Repeat the searches

Use Git checkouts of [the registry](https://github.com/dgoldman0/genetic-networks)
and [Discovery](https://github.com/dgoldman0/genetic-network-discovery) that
contain the commits in the [design](DESIGN.md). The commands below assume
sibling checkouts. The preparation script reads committed objects by
revision, without checking out a different branch. Use new output directories
for each run. With six workers the lineage and trio stage took about 20 seconds
on the study machine. The remaining searches ran in under ten seconds.

```sh
python3 -B prepare.py --registry ../../genetic-networks \
  --tool ../../genetic-network-discovery --out work/input
python3 -B lineages.py work/input work/lineage --workers 6
python3 -B verify.py --input work/input --lineages work/lineage
```

The first command validates [109 files](outputs/inputs.tsv) including
the merged panel, five primary source panels and their separate evidence,
the Discovery source with optional tree projection, the original placement
calibration and the [Study 21 mapping](../21_lineage_branches/outputs/projection.jsonl).
The 1,165 source exports represent 1,158 distinct observations. Seven
carry two sources. Of 763 historical people, 606 have a usable Y or
mitochondrial label. The modern panel contains no lineage observations.

The second command can run separately with just the input directory,
`shared.py` and `lineages.py`. The third command rebuilds the graph tables,
checks [11 earlier study files](outputs/archive_inputs.tsv), joins the results,
rebuilds the explorer in a temporary directory and compares every file to
the tracked output. Omit `--lineages` to reuse the tracked lineage results.
The two optional source trees from Study 21 use the Yleaf distribution of
YFull v14 and PhyloTree Build 17. [Study 21 documents the sources and
coverage](../21_lineage_branches/README.md#what-counts-as-a-match).
Mapping whole names across reference versions assumes stable meaning.
These are reported archive assignments. The procedure calls no new markers.

## Reading the tables

- [Starts](outputs/starts.tsv) gives two rows per person. The [pair list](outputs/matches.tsv)
  counts each match once. A pair counts as exact if either system has
  identical eligible labels. A second match on the other system cannot
  add the same pair twice. The backward runs found 8,309 ordered matches,
  including both directions for 524 pairs tied on panel mean year.
- [Calendar records](outputs/calendar.tsv) show the bounds and sources.
  GRO021.TW has a mean of 825 CE outside 850–1000 CE. RKF074.AG has a
  mean of 625 CE against an interval recorded as 600–650 BCE. The backward
  runs retain the panel means to reproduce the program. The timing analysis
  sets the 18 affected pair gaps to unknown, including 12 across panels.
  Neither person enters the measured links or family paths.
- In [panel counts](outputs/panel_counts.tsv), the two named panels each
  contribute one endpoint. The `disjoint` columns additionally require no
  common membership. The first two rows count distinct pairs across all
  five panels and across mutually exclusive memberships, respectively.
  In [cross-panel pairs](outputs/cross_panel.tsv), `study9` refers to the
  Study 9 genome-wide result, `neighbors` to the Study 20 neighboring
  comparison trigger and `comparisons` to the larger regional fit in its
  Mediterranean extension. Each score requires matching assay and master
  identifiers. Two dots mark an absent value. Missing scores supply no
  evidence against a relationship.
- The [three-panel table](outputs/three_panels.tsv) counts unordered sets
  within each system. The minimum span is the latest lower birth bound
  minus the earliest upper bound, floored at zero. Letters identify matching
  pairs in the three person columns. This descriptive check of transitivity,
  the earlier score lookup and the Pacific direct comparisons supplement
  the registered design. They do not change the inclusion rules.
- [Measured paths](outputs/measured_paths.tsv) and [paths with family records](outputs/family_paths.tsv)
  retain all shortest paths, including ties. The corresponding
  [measured](outputs/measured_pairs.tsv) and [expanded](outputs/family_pairs.tsv)
  pair tables report the selected path's `continuous_cm` and the maximum
  among shortest paths in `any_cm`. The toolkit's `disjoint` means two
  paths with separate intermediaries. The study's `disjoint_panels` refers
  to membership. Lengths are in centimorgans. Each interval must also have
  common physical coordinates on a single chromosome and map.
- [Measured components](outputs/measured_components.tsv) and [expanded components](outputs/family_components.tsv)
  include people with no links. [Contacts](outputs/contacts.tsv) ranks
  271 pairs through at least one shared measured contact. The
  [measured](outputs/measured_hidden.tsv) and [expanded](outputs/family_hidden.tsv)
  recovery checks hide each of the same 207 pairs in turn, removing both
  their direct segments and any accompanying family evidence.
- In [Pacific comparisons](outputs/pacific.tsv), each row uses the shortest
  path with strongest replication, prioritizing all links across all three
  scans, then the direct comparison across all three, then direct all-marker
  overlap, then the overlap through relatives. The last three tests use
  all-marker intervals on the path. Ties use the path string. Each measure
  takes the longest common interval for that test. Zero means none reached
  four centimorgans. The scans reuse the measurements and map offsets in
  [Study 2](../02_pacific/network/README.md).
- [Family configurations](outputs/trios.tsv) distinguish an open model's
  required transmissions from possible ones. Each count is the number
  of models with at least one compatible transmission of the specified
  type. Counts may overlap. The unchanged roles and dates determine which
  templates remain feasible. The selected middle person matters.
- [Modern extensions](outputs/modern.tsv) group the 110 intervals from
  103 modern pairs by historical origin and destination. Participants with
  several origins may recur. Deduplicating globally gives 93 new participant
  and destination combinations for 84 participants. The original ten blocks
  allow reassignment of 1,497 of 1,566 starting entries. Whole sets move
  together within each block, with seed 1348.

The merged panel contains no open proposals. Only the primary networks
enter this sweep. Source-specific queues and alternative panels stay
separate. Discovery's comparison of disconnected groups needs a complete
rectangle of comparable pair scores bound to the release. Genetic Kinship
requires separate marker observations for fitting pedigrees. The merged
release supplies neither input. This search issues no measurement requests
and writes no changes to the registry.
