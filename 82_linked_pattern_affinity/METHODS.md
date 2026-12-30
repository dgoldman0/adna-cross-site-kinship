# Study 82. Methods and reproduction

[Results](README.md) · [Initial design](DESIGN.md) · [Phase follow-up](PHASE_DESIGN.md) · [Input ledger](outputs/inputs.tsv)

## Study records

The original run used up to 16 workers. A fresh 12-worker replay took [235 seconds](runtime.tsv) on GEEKOM and reproduced all 29 initial tables byte for byte. Both panel builds were checked again after adding the phase design digest and printing `NA` for empty marker lists. The input arrays and selections were unchanged.

The original distance models included larger associations and substitutions. After inspecting those results, we [fitted a simpler model](pairs.py) with just the two predictors for cross-block pairs at one distance added to the twelve individual-marker predictors. It reused the original and phase experiment splits. This exploratory analysis added [one table](outputs/pairs_only.tsv). The eight-worker and six-worker runs on the two sets of generated files agreed byte for byte.

The initial design was fixed in `0d6e6e7`. A 16-seed engineering run outside the analysis checked array sizes and compilation. The simulation used `c09259f` and the estimates and controls used `7a30e00`. The initial observations motivated a new prediction about complete phase at 200 generations. Commit `337cb00` specified that test on fresh histories before scoring them. It also enabled masked diploid calls and a new boundary between fitting and evaluation seeds. The two experiments share marker selection, donor assignments and demographic assumptions. Fresh histories test reproducibility within this model.

The primary comparison is the turnover history with eight sparse samples and a 50-generation gap on each side. Its outcome is recorded in [decision.tsv](outputs/decision.tsv). This table applies the same checks to the Atlas subset as a diagnostic. Report the phase experiment separately. The [contrast tables](outputs/contrasts.tsv) include the effect of re-estimating the threshold, the effect conditional on the original threshold and a ranking comparison. All intervals are pointwise. Comparisons across study conditions have overlapping evidence.

## Public inputs

Start with the phased [Study 76 preparation](../76_community_pattern_persistence/README.md#reproduction-and-audit) and [Study 78 preparation](../PATTERN_METHODS.md). Study 76 verified the 1000 Genomes Phase 3 reference files, excluded listed relatives and aligned uniquely positioned, strand-unambiguous transversions to the GRCh37 grid. Its donor archive contains 125,036 sites in 1,399 people. The marker map for recombination and distance selection comes from those phased files. Study 78 provides the 2,801 original European marker observations, background ancestry transform, larger transversion grid, packed binary coverage and public roster with identity holds. The inherited source records include [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). No genotype bundle needs to be opened for this replay. To recreate the preparation, use the exact collection and complete 45-panel bundle from the earlier protocol.

The [panel builder](panel.py) checks the archived European arrays against the wider phased input, matches the earlier binary coverage profiles within site and removes four held templates. The remaining [772 masks](outputs/masks.tsv) represent 50, 102, 316 and 304 people at four cemeteries. Dates and population labels from those people never enter a simulated network. The 1,536 focal sites have mean callability of 53.1% across the retained templates. This average weights templates equally, whereas each simulated library is drawn with probability one quarter.

The [site table](outputs/sites.tsv) assigns each marker to a unique panel. A site index addresses the sorted simulation grid and a column addresses the source panel. The [block table](outputs/blocks.tsv) lists the three site indices and the polarity of the second alternative. The [window table](outputs/windows.tsv) lists both blocks and the range of their nine cross-block distances. The actual separation ranges are 0.070–0.429, 0.581–0.928 and 1.775–2.137 centimorgans. The 141 markers in the [regional comparison](outputs/atlas.tsv) are outside both the focal and background sets. The full simulation transmits 3,387 sites.

## Networks, observations and models

[Study 81](../81_mesoscale_pattern_affinity/METHODS.md) specifies donor sampling, inheritance, the 28 potential community samples and the five network layouts. Study 82 compiles its [transmission source](../81_mesoscale_pattern_affinity/regions.cpp) with two constants changed to 3,387 sites and 53 machine words. The map restarts at each chromosome. When the final birth cohort cannot supply 16 sampled people without shared parents or grandparents after 128 greedy orders, the simulator repeats that last generation. We retained all network seeds. We checked the unordered genotypes of the 320 founders and of the 448 sampled individuals at each gap for duplicates within those respective sets.

| Series | Seed range, inclusive | Use | Last-generation redraws |
|---|---|---|---:|
| [Original](outputs/main_hashes.tsv) | 0–1,919 | Fit 0–383, calibrate 384–1,151, test 1,152–1,919 | 3,464 |
| [Repeat](outputs/repeat_hashes.tsv) | 1,920–2,687 | Frozen original models and thresholds at 100 generations | 1,321 |
| [Less regional drift](outputs/weak_hashes.tsv) | 2,688–3,455 | Two regional generations, frozen models at 100 generations | 1,358 |
| [Phase](outputs/phase_hashes.tsv) | 6,000–7,919 | Fit 6,000–6,383, calibrate 6,384–7,151, test 7,152–7,919 | 3,490 |

[Simulation and scoring inputs](simulate82.py) pair mask and error draws in substitute settlements. The original three spans share simulated pedigrees. The [phase experiment](phase.py) uses nested 10% and 25% copy-exchange masks. It also samples both copies only where a template is observed, with the same missing sites as the two single-copy conditions. Each method sees the same per-site genotype counts in its comparison. Both the unordered diploid genotypes and the individual-marker scores agree exactly across the three complete-data phase conditions.

### From marker observations to regional affinity

The marginal model includes three coverage measures, three background frequency comparisons, two comparisons of ten reference ancestry coordinates, three focal frequency comparisons and one relative measure across the combined sites. The Atlas analysis replaces the focal panel in these measurements. Frequency comparisons are the mean product, mean squared difference and the product after subtracting each candidate's row and column averages and restoring the grand mean. Compare only shared observations. The reference allele variance has a floor of 0.01. Principal components use the frozen reference transform and the Discovery ridge projection at the background sites.

[Joint measurements](joint.cpp) use population sample covariances on the rows observed for both arguments. With signed binary observations, let n be the shared count, x and y the counts of positive signs and z the count positive for both. The sample covariance is `4(nz − xy) / [n(n − 1)]`. Require at least three rows. Product signs encode the association of alleles in a block. We sum products of the corresponding covariances across two populations and divide by the number of jointly measurable terms. We also supply the row and column contrast defined above. Missing comparisons contribute zero in both columns. This calculation never assigns an ancient haplotype to a particular person.

There are three within-block pairs per triplet. For each of the 256 windows per distance, the five signed values per side yield nine pairwise terms, twelve three-marker terms and four four-marker terms. The latter two groups contribute one pooled comparison. A change on one side maps the two alternative markers to each other, and maps their products with the anchor to each other. The other side stays fixed. The 20 terms involving the replaced marker contribute to a separate comparison. Both swap directions are averaged. The model can recognize a similarity to an alternative configuration without determining when or whether such a change occurred.

The [support tables](outputs/support.tsv) count terms over 32 candidate edges in each of five layouts per evaluation seed. These layouts reuse people. For instance, in the primary test 37.4% of possible short two-marker comparisons and 11.8% of four-marker comparisons were measurable. The [neighbor comparison](outputs/similarity.tsv) uses the raw mean product for that term group before fitting or contrasting rows. For each of the six true edges per turnover network, compare it to the other endpoint in the same province. Give ties half credit, including when neither side has a measurement.

### From comparisons to decisions

[Estimation](estimate.py) uses the Discovery logistic ridge solver with penalty one. We weight each adjacent candidate by 1/32, fit the two periods together and take the lower of the two edge scores for each corridor. One admission threshold applies to adjacent connections and a different one to corridors. Each is the 750th ordered maximum false score from the 768 calibration seeds for that method. Strict exceedance is required. We evaluate the fraction of networks with any error across all five layouts. Each observed corridor error rate stayed below 5%. The coverage-only edge model for 16 sparse people at 200 generations exceeded 5% (42 of 768). The coverage-only model is a negative control.

We resampled calibration and evaluation seeds independently 4,096 times and used the same draws across methods. For each bootstrap replicate we recomputed the cutoff and counted recoveries in resampled networks. The reported limits are the 2.5th and 97.5th percentiles. The fitted coefficients, donors and selected marker panel remain fixed. A zero-width interval on a test with no calls conveys little about power.

[Performance](outputs/performance.tsv) counts candidates, true calls, false calls and forced rankings for every layout. [Limits](outputs/limits.tsv) gives the threshold and error across all layouts. The [primary call ledger](outputs/calls.tsv) encodes the turnover truths and detections for the primary and repeat samples. Decode each hex string as bytes, reading the least significant bit first within each byte. Edges run in interval, middle, endpoint order. Corridors run in middle, early, late order. The rightmost index varies fastest. The `phase_` tables contain the corresponding 200-generation follow-up summaries.

### Controls

We [tested](checks.py) all 3,386 adjacent map intervals with 32,768 gametes. The maximum absolute [copy-change discrepancy](outputs/crossovers.tsv) was 0.00635. The [arithmetic check](outputs/arithmetic.tsv) recomputes the covariances by centering observations directly and independently enumerates partner swaps. The maximum covariance discrepancy was below 0.00000006. The C++ routines check invariance of marker counts and preserve each missing slot when shuffling. Within-person phase exchange preserves both alleles.

The [artificial positive control](outputs/positive.tsv) uses 256 short windows. Three independent signed alleles determine the fourth so that the product of all four equals a region-specific sign. Among 16 copies, each possible setting of the three alleles occurs twice. The first substitution changes the left partner and the next changes the right one. We evaluate the raw association score on 128 simulated sets of four regions with two intervals, giving 1,024 four-way comparisons per observation condition. The positive control supplies the substitution rule and strong regional dependence. It tests the measurement under those conditions.

## Reproduction

Use Linux, GCC with C++17 support, Python 3.13.18, NumPy 2.5.5 and SciPy 1.18.1. Import Genetic Network Discovery at `ffe1594e551a1f5f306ce1114f6decdd2987febe` and Genetic Pattern Atlas at `662a5f9368008a9f330651ac6815609f97a5ce1f`. Imported Adaptive Kinship, Genetic Kinship and Genetic Network Discovery versions were 0.5.0, 0.2.6 and 0.9.0. The panel builder verifies both Python source trees. The ledger includes the Study 81 source chain and upstream definitions for provenance. Only the Study 73 subset uses the Atlas store directly.

Set these absolute paths in the environment. Run from the repository root.

| Variable | Contents |
|---|---|
| `PRIOR` | Study 76 preparation with `modern.npz` |
| `PREP` | Study 78 preparation with `europe.npz`, `masks.npz`, `grid.npz` and `roster.json` |
| `STORE` | Atlas catalog store with manifest SHA-256 `91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41` |
| `DISCOVERY`, `ATLAS`, `PY` | Pinned source roots and analysis Python executable |
| `RUN` | Fresh directory for the panel, binary, seed records and output tables |

```sh
bash 82_linked_pattern_affinity/reproduce.sh
python3 -BS 82_linked_pattern_affinity/verify.py "$RUN/out"
```

[The runner](reproduce.sh) defaults to 12 workers with one numerical thread per worker. The source export, per-seed arrays and binary are disposable study intermediates. Keep the source preparations intact. The [standalone audit](verify.py) uses the standard library and can check the tracked outputs with no arguments. It verifies the release digest, source pins, marker matching, candidate counts, primary detections and the two principal decisions. Use `python3 -B 82_linked_pattern_affinity/figures.py` with Playwright and Chromium to rebuild the offline chart and test all 36 display combinations at two widths.
