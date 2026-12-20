# Reproducing the modern search

## Check the released results

From this directory run the following command with Python 3.11 or later.

```sh
python3 -B verify.py
```

The offline check needs only the standard library and this repository.
It verifies the [input register](outputs/inputs.tsv), hashes of the local
source tables and the 31 released tables. It reconstructs the shortest
paths independently of the toolkit, checks date compatibility from the
destination backwards, intersects measured intervals, checks the original
110 directed continuations and counts participants and extra comparisons.
It also reselects the strongest family hit using explicit lists, counts
cross-component opportunities and checks the reported randomization tails.
Regenerating the genotypes, numerical scores and random draws requires the
public inputs below.

## Input identity

The [design](DESIGN.md) fixes the cohorts and decision rules. Use separate
read-only copies of the following public research inputs and set the
corresponding shell variables. Each variable denotes a directory except
for the two packed matrix files.

| Variable | Contents |
|---|---|
| `RELEASE` | The release directory named in the design from `genetic-networks` revision `26a784840c04055c4836d506a939486fc81c4349`, including the merged panel and family records |
| `PLACEMENT` | The public `modern_placement` studies from `jewish-genetics` revision `c477d47614e3e3807d9678de4dc27ad62ff9866e` |
| `TOOLKIT` | The root of `genetic-network-discovery` revision `4ff2c5532cd690169dcfc71240a634ba5c84e5af` |
| `PREPARED` | Placement 08 prepared directory containing the nine frozen modern and historical files in the input register |
| `HISTORICAL` | Study 9 public archive `medieval_jewish_and_hist_2m.npz` |
| `PACIFIC` | Study 3 public archive `pacific.npz` |
| `AADR` | Public v66.p1 2M compatibility SNP, IND and compressed TGENO files from [AADR](https://doi.org/10.7910/DVN/FFIDCW) |

The prepared arrays derive from Behar et al. (2013), Estonian Biocentre
khazar3, and Bray et al. (2010), [GSE23636](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636).
The historical archive combines AADR with public accessions PRJEB107193,
PRJEB53475, PRJEB106907 and PRJEB55223. The input register distinguishes
upstream sources from the exact prepared files read here. To reconstruct
the prepared directory, use the preparation stage in the public Placement
08 reproduction instructions and verify the modern and historical locks.
The public Study 3 extraction is in [prepare_public.py](../03_adaptive_kinship/prepare_public.py).

## Rebuild

Use a fresh copy of this study with its sibling studies. The metadata step
reads the public projects and copies the six scoring source files into
the ignored study work directory. All compiler products go there as well.

```sh
python3 -B prepare.py "$RELEASE" "$PLACEMENT" "$TOOLKIT"
python3 -B sensitivity.py --prepare
```

Run the numerical steps on the compute host with the study code, its
prepared work directory and the input, roster, site, arm, route and family
tables. The reproduction used Linux, Python 3.13.18, NumPy 2.5.5,
GCC 15.2 with C++17 and OpenMP, and zstdcat. The driver limits numerical
libraries to one thread and the original direct screen to four workers.

```sh
nice -n 15 python3 -Bu run.py "$PREPARED" "$HISTORICAL" "$PACIFIC" "$AADR"
```

Bring back the compact output tables and run the offline check again.
A clean replay on GEEKOM took 205 seconds, including input checks,
48 seconds for the modern comparisons, 30 seconds for continuous paths
and 94 seconds for the marker comparisons across disconnected groups.
This excludes upstream data preparation and file transfers.

## Reading the tables

- [People](outputs/people.tsv) records age-independent burial bounds in
  calendar years, source memberships, recorded review flags, the graph
  component and the reassignment block. The two date holds are isolates.
  [Arms](outputs/arms.tsv) includes recorded, measured and candidate
  evidence. Only [spans](outputs/spans.tsv) carry measured intervals.
  Pacific endpoints were interpolated on the modern GRCh37 genetic map.
  Historical coordinates in the original test were preserved.
- [Alignment](outputs/alignment.tsv) compares all 1,145,078 positions with
  direct public calls for each of 501 people. The remaining six Tàrrega
  profiles use the pinned historical archive. Prior duplicate reviews cover
  the 7,140 Pacific pairs and seven technical replicates in Study 9.
  Four unavailable skeletal codes remain unknown. The analysis introduces
  no newly confirmed historical relatives.
- [Entries](outputs/entries.tsv) records direct matches. A seed identifies
  one modern pair at a given [window](outputs/windows.tsv). A and B denote
  the Behar and Bray arrays. The grid identifies the two arrays supplying
  a seed. Scores are rounded after selection. [Local](outputs/local.tsv)
  contains the leave-family-out Pacific screen. The retained analysis keeps
  the intersection on seed and historical person in the Pacific and all
  original matches elsewhere.
- [Controls](outputs/controls.tsv) samples 12 people per historical panel
  every 80th window, starting at the first. The numerical reference and
  compiled contrasts agreed. Of 11,410 adequate comparisons, 27 originally
  passed the two-half test and 8,034 passed after copying a supported modern
  allele into half the calls in expectation. This control tests detection
  before tract fitting. It does not measure sensitivity to actual descent.
- [Continuations](outputs/continuations.tsv) collapses 74,206 path witnesses
  into 16,524 distinct seed, origin and destination combinations. Counts
  in the ordered and feasible columns include repeated paths. The example
  is a shortest feasible path with the longest common span at that depth.
  The multi column indicates any feasible route through at least two
  historical links. Destination flags require the same modern pair and
  window to qualify again. [Participants](outputs/participants.tsv)
  contains binary indicators for the main and sensitivity outcomes.
- [Calibration](outputs/continuity.tsv) uses the original random stream
  seeded with 1348 for the first ten blocks. The extension uses a separate
  stream initialized with the string `1348:extension` so the additional
  blocks leave every original draw intact. Draws are paired across rules.
  In the full screen 464 historical people and 24,638 matches could move.
  Each tail includes ties and one added observation. A constant statistic
  gives no information about specificity.
- [Reach](outputs/reach.tsv) allows up to two intermediaries between the
  historical starting point and destination. Counts of earlier targets
  and disjoint paths refer to any qualifying origin at that depth or less.
  A comparison can satisfy both conditions. The [family results](outputs/family_results.tsv)
  remove all windows of the strongest historical person before checking
  support on a different chromosome. Same-pair support is a separate
  comparison using the complete group. The site and group omission checks
  were added after inspecting these results.
- [Shared starts](outputs/shared_starts.tsv) counts a modern pair once per
  window and model. The linked flag requires two distinct nonsingleton
  components. The interpanel flag requires both Pacific and other matches.
  [Marker opportunities](outputs/marker_windows.tsv) include failed
  comparisons. [Retained successes](outputs/marker_retained.tsv) give the
  off-array marker scores. Full trial records, uncollapsed paths and
  matrices stay in the ignored work directory.
- The registered exchange draws use seed 1349. The exploratory
  [conditional comparison](outputs/bridge_cells.tsv) uses seed 1351 and
  fixes the number of shared positive starts in each window and grid.
  Matching a random ordered subset of positive starts from each region
  preserves that count. The outcome is the number of such starts having
  at least one successful off-array historical comparison. Modern pair
  properties, historical marker availability, different numbers of
  opportunities and dependence between nearby markers can still affect
  this comparison.
