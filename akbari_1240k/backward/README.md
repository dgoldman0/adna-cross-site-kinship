# Backward snowballing through the Akbari captures

A stretch of chromosome shared by modern people can lead to earlier
matches that were too weak to stand on their own. Some historical
pairs emerge with different modern partners and persist when fewer
markers are available. These leads identify stretches worth examining
in detail. Shared population history can also produce them.

Read the [results](RESULTS.md) for the overall comparison and worked
examples. The [design](DESIGN.md) specifies the primary search. The
[closer matching](SENSITIVITY.md), [repetition](REPETITION.md) and
[common marker](ARRAYS.md) checks are exploratory. The study leaves
the Genetic Networks registry unchanged.

## Following a match in the tables

Start with [stability.tsv](outputs/stability.tsv). Each row identifies
an intermediate, an earlier target and a chromosome window that recurred
under at least one of the two marker rules. Set `stable_disjoint` to
`1` to require a repeat under both rules with at least two modern pairs
sharing no participant. Each `without_` column asks whether such pairs
remain after removing starts involving the named modern panel. This
recounts the original starts with the historical tests held fixed.

The scores in that table use markers outside all three arrays. The
`outcome` column names the first failed historical check or records
`passed`. A zero in either starts column means no qualifying repetition
under that rule. To see the original modern pairs, join on `window`,
`intermediate` and `target` in [repeated.tsv](outputs/repeated.tsv).
The `seeds` column lists the starts.

| Table | Unit and interpretation |
|---|---|
| [Starts](outputs/starts.tsv.gz) | One modern pair and interval per `seed`. The partners `a` and `b` link to [modern profiles](outputs/modern.tsv). The [window map](outputs/windows.tsv) gives genetic distance in centimorgans and GRCh37 base positions. |
| [Direct matches](outputs/direct.tsv.gz) | One row per start and matching Akbari `person`. The [roster](outputs/roster.tsv) gives source identifiers and mean years before 1950 in `bp`. |
| [Historical paths](outputs/paths.tsv.gz) | One passing historical comparison per start and ordered pair. A new path has `already=0`. Priority also requires `fine=1`, `regional=1` and `direct_regional=1`. |
| [Opportunities](outputs/opportunities.tsv) | Counts by window and partner grid, including ties, sparse tests, control exclusions and successive filters. |
| [Reach](outputs/reach.tsv) | One row per modern participant, including those with no qualifying partner. `additions` counts distinct earlier people outside that participant’s direct matches. `priority_outside_direct` counts paths. |
| [Controls](outputs/controls.tsv) | Observed and reassigned fractions among assessable comparisons. `regional` uses the primary exchange, `neighbors` the tighter groups and `union` the common exclusion. |

The [ranked examples](outputs/review.tsv) show the strongest result
on each of up to ten different chromosomes per subset. The ranking
uses the minimum of the two direct half scores and the two historical
scores. [Locations](outputs/locations.tsv) count distinct historical
pairs by window. Adjacent windows can overlap.

## Scope and marker selection

Either modern participant can initiate the search. We retain each
qualifying pair once per interval, without a cap by location or
population. The [grid codes](outputs/grids.tsv) identify the original
Behar participants (`A`), the restored Behar pilot (`P`), Bray (`B`)
and Gladstein–Hammer (`G`). The original composition and thresholds
come from [Modern Placement 08](https://github.com/dgoldman0/jewish-genetics/tree/b93c56acee0441bc04b86715c764a56eead0c2e6/modern_placement/08_single_seed).
Restored participants use the corresponding original grid frequencies.
Grids involving Gladstein–Hammer use allele frequencies estimated on
the relevant participants and retain frequencies from 0.10 to 0.90.
Of 3,156,328 modern pairs, nine met the close kinship exclusion. None
of the profiles met the duplicate rule.

Both historical roles use [observed Akbari capture calls](../README.md).
Of the 711,580 positions shared with the intake grid, 700,573 had calls
on the unambiguous modern placement map among the eligible captures.
The [projection](outputs/projection.tsv) retained 461,143 markers,
including 82,685 transversions, after masking the specified regions
and requiring at least 20 calls and frequencies from 0.05 to 0.95.
The reference comprised 8,010 people from the unrelated subset outside
identity review. The regional checks add the equivalent of 50 pooled
observations to each regional frequency estimate. The historical step
uses 252,805 eligible markers outside the two original arrays, or
214,482 outside all three. Each comparison uses only the relevant window.

## Verification and reproduction

Run `python3 -BS verify.py` from this directory to verify the
[checksums](checksums.tsv), source roster, direction, counts, thresholds,
exchange summaries and repeated leads offline. The compact files contain
scores and public identifiers. Recalculating the scores requires the
source observations. The [input manifest](outputs/inputs.tsv) and
[genetic fit](outputs/fit.tsv) give the exact hashes.

For a fresh rebuild use a Linux host with Python, NumPy, h5py and
a C++17 compiler with OpenMP. The tested versions were Python 3.11.18,
NumPy 2.4.6, h5py 3.16.0 and g++ 15.2.0. Allow about 12 GiB of working
space beyond the inputs. The main screen took about five minutes on
the study machine with 11 workers. The additional controls and table
checks take about another minute.

1. Set `JEWISH` and `DISCOVERY` to the public
   [Jewish genetics](https://github.com/dgoldman0/jewish-genetics/tree/b93c56acee0441bc04b86715c764a56eead0c2e6)
   and [Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/c8ce6a219d297095e39413d5c6535008dccb0912)
   checkouts. Export both variables and run `bash stage_sources.sh` in a fresh checkout of this
   study. It extracts the pinned source revisions and small tables to
   `work/`. These can be staged separately from the compute host.
2. Set `PUBLIC` to the root of the public caches described in the
   [modern input list](https://github.com/dgoldman0/jewish-genetics/blob/b93c56acee0441bc04b86715c764a56eead0c2e6/modern_placement/04_backward/outputs/inputs.tsv).
   The script reads the Behar and Bray inputs, the marker map and the
   four checked Gladstein–Hammer arrays in
   `shared_public/aadr_cache/tier2_matched.npz`. Set `SEEDS` to the
   prepared Modern Placement directory containing `all.tsv`, `windows.tsv`,
   `both_arrays.npy`, `map.npz` and the `AA`, `AB` and `BB` archives.
   The default location is the prepared cache from Historical Network 18.
3. Set `AKBARI` to the [capture intake](../README.md) directory containing
   `work/full/capture_panel` and the [kinship screen](../screen/README.md)
   fit in `screen/work/common/embedding.npz`. Set `FIT` to override the
   fit location. The script checks the exact digest.
4. Export these variables, set `PYTHON` to the interpreter and run
   `WORKERS=11 bash reproduce.sh all`. The script checks package
   versions, samples every 97th start for the pilot, runs the survey and
   verifies `work/results/` against the released checksums. Use
   `python3 -B figure.py` with Matplotlib to redraw the comparison
   from the released tables.

The [pilot](outputs/pilot.tsv) and the full run produced identical
eligibility masks, direct entries and historical paths for the 872
sampled starts. The compiled historical routine was checked against
the Discovery calculations at successive filter stages. The common
marker scores for repeated leads use the reference calculation directly.
