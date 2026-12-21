# Running the adaptive screen

Use Python 3.10 or later, NumPy, SciPy and GCC. Public extraction also uses `zstdcat`. The benchmark used Python 3.13.18, NumPy 2.5.5 and SciPy 1.18.1 with one numerical thread. Eigenvectors at nearly tied eigenvalues and borderline splits can vary across numerical libraries. Run the commands below from this directory on a compute host. Pair matrices grow quadratically with the number of people. The largest test here comprised 1,090 primary individuals.

## A new public panel

Supply the following three files in the same row and marker order.

* A tab-separated roster has one row per archive row, with unique `genetic_id` and a nonempty `master_id` identifying the person. Include any repeated assays as `role=SELF_CTRL`. The default role is `PRIMARY`. Each primary must have a different master identifier. Set `damage=1` for damage-restricted samples. The historical suffixes `_d` and `_pmd` are also checked. Resolve likely duplicate skeletons during roster preparation. The software cannot establish identity from names alone.
* A NumPy archive contains `genetic_id` as a vector of Unicode strings and `packed_mat` as an unsigned byte matrix with one person per row. Each byte stores four genotypes from high bits to low bits. Values 0, 1 and 2 give copies of one allele and 3 denotes missing data. Pad the last byte to four positions. The optional scalar string `snp_sha256` binds the archive to the exact marker file. The supplied extractor sets it. Without that digest only dimensions and ordering checks are possible. The old Viking archive with object identifiers is accepted only at its recorded byte digest.
* The six whitespace-separated columns of the marker file are marker ID, numeric chromosome, genetic position in Morgans, base position and two alleles. Use the pilot's human genome build and ordered genetic map. All 22 autosomes must have retained markers.

The pilot's segment engine is imported from the adjacent Viking study after a hash check. If the neighboring checkout differs, pass `--pilot` with the Stage 2 file from commit `b33aee7`. The compiler works in a temporary subdirectory of the output directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B adaptive.py --roster panel.tsv --archive panel.npz \
    --snp markers.snp --out outputs/example --cache work/example.moments.npz \
    --pairs work/example.tsv
```

Use a separate output directory for each panel. The optional cache stores overlap, mismatch and expectation matrices by chromosome set and marker type. The cache key includes all three input hashes, marker floor and calculation version. The optional pair file records every unordered primary pair, including the reason for any withheld score. Interpret the numerical columns only for rows marked `scored`. The compact output includes every threshold crossing in `screen.tsv`, with the final disposition in `call`. Join by both identifiers. No location, published family links, dates, ancestry labels or target number of groups are needed.

## Review dates after scoring

The [calendar review](temporal.py) reads a completed screen or stability table.
It shares the calendar calculation with Genetic Network Discovery 0.6.
Set `BUILDER` to that checkout and run from this directory. The following
example keeps the 101 rows of the later Pacific screen and ranks the 100 that
passed its allele checks.

```sh
python3 -B temporal.py --builder "$BUILDER" \
  --roster ../02_pacific/outputs/pooled/roster.tsv \
  --pairs ../02_pacific/adaptive/outputs/periods/late/screen.tsv --out work/dated
```

For a stability table with several studies, supply `--study pooled` or the
appropriate single study. Choose a fresh output directory. Each row of
`pairs.tsv` retains all the source columns. The genetic rank orders eligible
leads by decreasing all-marker score. The dated rank puts compatible pairs
first, unknowns next and pairs outside the assumed window last. Within each
class the score takes precedence and higher calendar compatibility breaks
ties. Forced tests, identity holds and failed allele checks receive no rank.
Genome-wide leads keep their eligibility when a stable interval is absent.
A calendar result never changes the scanner's thresholds or evidence label.

The roster supplies `genetic_id`, `master_id`, optional `full_date` and
`date_ce` (or `mean_ce`). Supply a portable historical panel with `--panel`
instead of a roster to use its identifiers and dates. The reported release
is the SHA-256 of the roster bytes or the canonical panel digest. For
individual age estimates or reviewed dates, pass a tab-separated file with
`--dates`. Use these headings in this order.

```text
release	person	kind	early	late	age_min	age_max	source
```

Give an inclusive burial interval and age range in years for `burial`.
Use zero ages for a direct `birth` interval. Mark disputed dates as `hold`.
Unrecognized dates and inconsistent archive means leave the calendar unknown.
The [worked study](../10_dated_networks/README.md) supplies a reviewed file
for the integrated network. Each input year and age receives equal weight.
Without a specific age estimate the calculation uses 0–100 years at death.
This can make birth ranges broad. Archaeological phases shared by several
burials can also make their dating errors dependent.

For each pair, A is the first individual. The column `time_ab_2` gives the
probability under the stated date assumptions that B could be born two
generations after A, allowing 12–60 years per generation. The reverse
comparison is `time_ba_2`. The default `--steps 3` reports one to three
generations. The sibling window permits a birth gap up to 48 years.
`time_kin` includes peers and any birth gap up to 60 years times the step
limit. Each corresponding `time_log_` column gives the natural log of the
compatibility mass divided by the number of allowed integer lags, assuming
a uniform net lag over that window. Zero mass gives negative infinity.
These are conditional date comparisons. They cannot estimate the probability
that the people were relatives. Examine the genetic results separately.

## Automatic marker stability

The [stability experiment](STABILITY.md) runs as a separate end-to-end screen. It fits the same population hierarchy and uses the combined regional settings from the benchmark. These add a regional adjustment to expected differences and set the segment model's chromosome multiplier to one. The program checks coincident lengths on all markers and transversions, then tests the stability of every qualifying pair. The original `adaptive.py` command and its decisions are unchanged.

Use the three public inputs described above, a chromosome map with nondecreasing genetic positions and a fresh output directory. The computation uses Linux process workers and requires GCC. Set the numerical library variables as above. No precomputed list of pairs, region boundaries, reference relationships or case inspection is required.

```sh
nice -n 15 python3 -B stability.py --roster panel.tsv --archive panel.npz \
    --snp markers.snp --out outputs/example-stability --workers 8
```

The program fits the background from the whole panel and runs the segment model for every initial threshold crossing. For each joint-length positive it runs 20 randomized selections and 20 paired controls. A larger panel with many triggers can take substantially longer than the [benchmark](STABILITY.md#reproduce-the-experiment). Use `--cache work/example.moments.npz` to save or reuse the initial chromosome summaries. To check an existing run, repeat the command with `--replay` and a different worker count. Replay reverses pair scheduling and compares all six tables byte for byte without replacing them.

### Reading the automatic result

Use `pairs.tsv` for downstream processing. Its `evidence` column records one of the following outcomes for every threshold crossing.

| Value | Meaning |
|---|---|
| `stable` | The pair retained a genome-wide flag. At least 11 of 20 selections supported the same full 12 cM interval within an original joint stretch. |
| `unstable` | The pair retained a genome-wide flag and met the initial joint-length criteria. No original 12 cM interval reached 11 votes. |
| `genome` | A genome-wide flag survived the identity and allele checks. The segment or joint-length requirement failed. |
| `asymmetric` | The genome-wide allele check failed. |
| `check_identity` | The identity guard withheld a flag for a possible repeated assay. |

The first three values all preserve a genome-wide flag. Stability measures reproducibility under marker selection. It cannot establish a family connection. The benchmark also includes forced comparisons for diagnosis. In those tables `trigger=0` always means the pair failed the initial screen, whatever its segment evidence.

Report all qualifying genome-wide flags alongside the stable subset. When a transversion scan returns no interval, check where it lost the signal before interpreting the absence. A gap in coverage can interrupt a stretch even when many markers are available elsewhere. Record insufficient coverage separately from observed allele conflicts. A genome-wide lead alone cannot locate a shared stretch.

The separate [three-person study](../08_joint_pedigrees/moedling/README.md#finding-the-middle-person) illustrates this distinction. Its [segment scanner](pedigree.cpp) resets at empty half-centimorgan bins. The two documented parent–child pairs at Mödling reached peak transversion scores of [9.52 and 6.23](../08_joint_pedigrees/moedling/outputs/arm_scans.tsv). Both fell below that scanner's opening penalty of 10 before the length filter applied. The genome-wide pedigree fit still favored the recorded structure on transversions. The opening penalty belongs to that scanner. The [automatic stability test](STABILITY.md) uses the marker-selection and voting rules above.

* `pairs.tsv` records the forward result in `original`, the joint-length decision in `joint` and its eligible intervals in `baseline`. Each interval uses chromosome, start and end separated by colons, with positions in centimorgans. `priority_passes` counts selections passing anywhere. `priority_votes` counts selections covering the best original 12 cM window, identified by `priority_window`. A zero has no supported window. `NA` denotes an untested pair. The corresponding `density` fields use the count-matched controls.
* `draws.tsv` gives each selection's marker counts, original segment decision, joint decision, log likelihood ratios and voting intervals. Counts include markers after thinning on chromosomes entering the selection step. `tracks.tsv` gives piecewise constant votes for each chromosome and selection method, including votes outside the original stretches. Each comma-separated entry gives start, end and votes, separated by colons. The end is exclusive. Divide votes by 20 for the empirical frequency. Omitted positions for evaluated pairs have zero votes.
* `summary.tsv` records eligibility and outcomes at each required vote count. The `screen` columns require entry through the initial screen. The benchmark's `direct` totals are available only when all scorable comparisons in a group went through the segment test. Input digests and fixed parameters appear in `inputs.tsv` and `method.tsv`.

### Deterministic selection

For each draw, chromosome and marker panel the program shuffles the ordered indices of jointly called markers by Fisher–Yates. The initial 64-bit state is the bitwise union of `0x41444e4100000000`, the draw number (1–20) shifted left eight bits, a transversion indicator shifted left six bits and the autosome number (1–22). [The C routine](marker_priority.c) uses SplitMix64 with rejection sampling for each bounded integer. The same rule applies to every pair, independent of names, labels, worker and processing order. Accept each index in priority order unless an accepted marker lies less than 0.035 cM away. Supply the selected markers to the segment model in chromosome order. The density control toggles the high bit of the initial state and draws the same number of indices from the original forward selection without replacement.

The [interval calculations](stability_rules.py) use integer hundredths of a centimorgan. For each draw that passes the joint test, an overlap from start to end permits a complete 12 cM window to begin anywhere from start through end minus 12 cM, inclusive. Restrict these starts to original qualifying intervals and count distinct supporting draws. This gives a single automatic decision even if the strongest location varies between selections.

## Learning the background of segment sharing

The [background experiment](BACKGROUND.md) compares each pair to other pairs with similar coverage and inferred genetic memberships. Use the same three files as above, Linux, GCC and G++ with C++17 support. The ordinary command needs no labels, predetermined time boundary or reference pair list. Use a fresh result directory. Set the numerical thread variables as above.

```sh
nice -n 15 python3 -B background.py --roster panel.tsv --archive panel.npz \
    --snp markers.snp --out outputs/example-background --workers 8
```

The command fits the combined regional model. It reports the existing screen separately and tests a wider set of pairs with regional scores of at least 1.5 on all markers and 0.5 on transversions. This wider search omits the initial 5% mismatch deficit threshold. The damage restrictions, identity and allele checks, joint lengths and priority selection rule remain in place. The program measures every scorable pair up to 50,000 pairs. For larger panels it draws 50,000 without replacement in roster pair order with NumPy PCG64 seed 20261219 and measures any additional search targets. Only the initial sample can supply the reference pairs. Additional benchmark controls enter solely for evaluation.

The program links people placed in the same provisional family in any rotation and takes connected components across the three rotations. It excludes identity concerns, reference pairs within one component and both focal components. The optional `--exclude withheld.tsv` removes exact edges from the reference pool. Supply columns `id1` and `id2` with distinct primary genetic IDs. The genotype fit stays fixed. The benchmark uses this exclusion for known relationships and earlier Viking cross-site positives. Results labelled `inferred` omit the edge list.

For each focal person and prospective comparison person, sum the minima of their normalized weights on corresponding branches in each rotation. Average the three sums. Both ends of a possible pairing must have at least 0.5 membership overlap. The smaller count must be at least half the larger for each person's observed marker count and for the two pairs' shared all-marker and transversion counts. Multiply the two membership overlaps by the square root of the product of the four smaller-to-larger count ratios. Use the better eligible orientation. In decreasing score order, breaking ties by roster pair order, keep up to 64 pairs, using each family once. The coverage comparison omits the membership conditions and factors.

### Reading a background result

* In `pairs.tsv`, `route` indicates automatic entry to the wider search. The `trigger` and `flag` fields describe the previous combined screen. The `original` field gives the segment model's disposition even for diagnostic pairs. A disposition alone cannot promote a pair. The automatic result requires `route=1`, at least 11 votes and a matched rank at most 0.05 with at least 19 comparisons. A zero with limited or insufficient support leaves the tail unresolved.
* `total_cm` and `longest_cm` describe original coincident stretches at least 12 cM long, before the joint test. Only joint positives undergo the 20 priority selections. Each passing selection contributes the summed length that overlaps the original qualifying stretches continuously for at least 12 cM. Divide by 20 to obtain `retained_cm`. Other comparisons have zero retained length by construction. The `peer` columns give counts of reference pairs with qualifying spans, joint or stable evidence and means across all reference pairs for lengths and mismatch fractions. Divide each count by `matched_peers` for the corresponding frequency when supported.
* In each of `matched`, `coverage` and `inferred`, `peers` gives the reference count and `ge` counts references with at least the focal retained length. Rank is `(1 + ge) / (1 + peers)` with ties included, or `NA` below six comparisons. At 6–18 comparisons, `support=limited` means even the strongest possible result exceeds 0.05. These descriptive ranks involve correlated comparisons and give no calibrated false discovery rates.
* `summary.tsv` separates automatic outcomes from full diagnostic groups. In the benchmark `missed_combined` means scorable known relatives missed by the combined regional screen. The historical `missed_known` group refers to misses under the earlier adaptive model. `contrast.tsv` compares equal-weight averages of the reference groups for stable automatic search targets meeting the same minimum sample size in both methods. `reference.tsv` describes the whole eligible reference pool before matching. Its hashes cover the ordered rows of 64 signed little-endian 32-bit pair indices per target with −1 padding.
* For each joint positive, `audit.tsv` lists selected indices in order for each method. Look these up by study and index in `donors.tsv`. Indices are zero-based positions among scorable pairs in roster order. `families.tsv` records the union of inferred families. `inputs.tsv` and `method.tsv` identify sources, seeds and settings. The [benchmark report](BACKGROUND.md#reproduction) gives the commands to reproduce all results.

### Optional read evidence and replay

Supply `--counts counts.npz` to tabulate within-person and between-person mismatch in `reads.tsv`. This file is independent of ranking. The archive contains the scalar marker file hash `snp_sha256`, unique Unicode `genetic_id` values, aligned one-dimensional `chrom` and `bp` integer arrays of unique, sorted, one-based autosomal positions, `cm` in centimorgans and Boolean `tv` for transversions. Supply nonnegative integer read counts `a` and `b`, each shaped people by positions, in the marker file's allele order. Use the same autosomal masks and read filters as the [public read analysis](../02_pacific/adaptive/EPI_READS.md). The caller supplies the mapping and allele alignment. The program checks the marker file hash, array shapes and coordinate order. It uses the existing genotype likelihood model at depth six or higher with at least 20-fold support over the second genotype in both people. For joint positives it partitions sites by the original coincident intervals using inclusive positions rounded to 0.01 cM. A missing profile gives `read_sites=NA`. The program never imputes within-person variation from the single calls.

The `--cache` argument names a directory, defaulting to `work/background`. Measured blocks of up to 1,000 pairs carry checksums. Resume with the same command after interruption. To compare against existing tables without replacing them, add `--replay`. Supply a fresh cache directory to recompute all segment measurements. The registered benchmark still uses its frozen regional fits. A new public panel fits the regional model from the supplied inputs.

## Reproduce the three studies

The toolkit contains the shared methods, the Viking and medieval results, and comparisons across studies. The [Pacific directory](../02_pacific/adaptive/README.md) contains the pooled and separate Pacific results, regional tables, read studies and figures. Run the following commands here. Each script resolves its inputs and outputs from its own location.

Put the [six public files](outputs/inputs.tsv) together under their listed basenames. These comprise four files from [the Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) release v66.p1, [Feldman supplementary tables](https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008767-mmc4.xlsx) and [the matching Poseidon archive](https://server.poseidon-adna.org/zip_file/2026_Feldman_Oceania?archive=community-archive&package_version=1.0.0). The previous studies' published rosters and compact comparison files are part of this checkout. The extractor verifies all six digests, checks the Pacific marker alignment against the earlier record and rebuilds the matrices under `work/`. The medieval cohort follows the [registered eligibility rules](DESIGN.md). Raw genotypes and complete pair lists stay outside version control.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
public=../02_pacific/work
map="$public/v66.p1_2M_compatibility.aadr.patch.PUB.snp"
nice -n 15 python3 -B prepare_public.py "$public"
nice -n 15 python3 -B run_public.py --snp "$map"
nice -n 15 python3 -B run_public.py --snp "$map" --replay
python3 -B ../02_pacific/adaptive/figure.py
python3 -B -m unittest -v
python3 -B verify.py
```

With local copies of all six public files, one measured run took 12 seconds for preparation, 56 seconds for scoring without cached moments and 53 seconds for replay. These wall times depend on hardware and load.

The replay strips roster fields except the two identifiers, role and damage restriction. It bypasses the moment caches, recomputes all fits and segment checks, and compares the bytes of each analysis table and the full pair file. The roster hash necessarily changes. The replay excludes the input manifest and any later comparison using study metadata. For a compact checkout, `python3 -B verify.py` uses only the standard library to check the saved panel summaries, public records, branch weights, threshold decisions, controls, replay record and figure. Run the unit tests separately to exercise the numerical routines on synthetic panels.

The [period follow-up](../02_pacific/adaptive/PERIODS.md#reproduction) provides separate commands to reproduce the early and later fits, compare them using pooled marker frequencies, and inspect exclusions at each step. The replay above covers the three original adaptive panels.

The [regional comparison](REGIONAL.md#reproduction-and-records) reuses those three panels and the two independent period fits. It tests interval-specific expectations and the segment model's chromosome percentile adjustment separately. These experiments leave the default screen unchanged.

## From two comparisons to a family

The [joint pedigree command](joint/README.md) calls Genetic Kinship in the Discovery checkout. It tests a proposed intermediary using single-allele observations from all three people. Supply the eligible observations before spacing. The command spaces all markers and transversions separately at 0.05 centimorgans and reports both fits, including ties. With a reviewed path of four to six people, the optional `--path` diagnostic shows how the alternatives change as additional relatives enter the fit. The pair scanner and its thresholds stay unchanged.

## How a pair receives a score

1. **Count differences.** Include at least twelve primary individuals. The marker call floor is one quarter of the panel rounded up, bounded below by eight and above by 50. Require heterozygosity of at least 0.02. Exclude chromosome 6 positions 25–35 million and chromosome 8 positions 7–13 million, inclusive. For allele dosages divided by two, the expected mismatch of the observed calls is `x + y − 2xy`. Sum across jointly observed markers. The unadjusted expectation sums `2p(1 − p)` from the primary sample. Repeat for transversions alone. That subset reduces sensitivity to transition-specific errors and overlaps the full set.
2. **Separate chromosomes.** Assign chromosome number `c` to set `(c − 1) mod 3`. For scoring set `h`, use sets `h + 1` and `h + 2` modulo three for learning and validation. During fitting, a pair with fewer than 400 shared markers has zero weight. Weight grows in proportion to overlap up to 6,000 markers. The scoring chromosomes enter neither the family mask nor the hierarchy for that rotation.
3. **Limit family influence.** From the two development sets, compare each pair's mismatch ratio with the lower of the endpoints' median ratios to their third through eighth closest eligible peers. Require an initial deficit above both 10.5% of this value and 3.5 sampling standard deviations. Connected components each receive one total vote. Exclude all comparisons inside a component from fitting. After each fit, add pairs more than 6.5% below the peer value and more than both 9% and four sampling standard deviations below the fitted expectation. Repeat until the mask is unchanged or six passes have run. Components are provisional exclusions. They can include people who share a population background. Track them in `memberships.tsv` and `iterations.tsv`.
4. **Learn subdivisions.** Remove robust individual effects from normalized differences. Use the leading eigenvector of the clipped, weighted similarity within each group. Split this coordinate at the optimal weighted two-means boundary. Require six effective observations per side and at least a 1% reduction in weighted squared prediction error on validation chromosomes. Stop after six levels or at a rejected split. Interpolate between centers to obtain fractional weights, then multiply the weights down each path. Hard assignments direct recursion only. `nodes.tsv` records the last fitted tree in each rotation, including why each branch stopped.
5. **Predict the ordinary mismatch.** On the development sets fit individual effects and interactions between fractional groups with clipped residuals. Fit the transversion expectation separately on the same memberships. Apply each multiplier to its held-out expected counts and sum across rotations. Divide observed mismatches by that sum to obtain the adjusted ratio. The score is the deficit from one divided by the square root of `0.70 / expected + variance`. Here variance averages residual estimates across rotations. They use clipped squared residuals, subtract sampling variance, shrink sparse group combinations toward the overall estimate and impose a floor of `0.006²`. See [the estimator](hierarchy.py) for the exact weighting. These scores have no assumed tail probability.
6. **Withhold or inspect.** Require 3,000 shared markers including 600 transversions, six effective outside peers per person on both marker panels in each rotation, and no unresolved mask additions touching the person. Withhold if the predicted multipliers span more than 0.06 across rotations on all markers or 0.10 on transversions. Damage restrictions take precedence over other exclusions except insufficient overlap. The reported status gives one reason per pair. Above the all-marker and transversion thresholds of 4.43 and 2.0 inclusive, require an all-marker ratio at most 0.95. For each trigger, the pilot's thinned hidden Markov model uses the learned multipliers and its upper chromosome percentile adjustment. Excess sharing must favor both reference and alternate alleles on both panels. The `genome` and `segment` calls pass those conditions. Only `segment` meets the pilot's additional tract rules. `asymmetric` and `check_identity` remain outside the flags. The latter includes near-uniform ratios around 0.50 or extreme transversion similarity with consistently high segment probabilities. Inspect skeletal records, sex, uniparental lineages, dates, the archive relationships and the source publications before interpretation.

## Reading the comparison

`validation.tsv` reports held-out root mean squared errors on pairs with 1,000 or more overlapping markers in the scoring set, or 200 transversions for that subset. `agreement.tsv` compares pairwise dot products of membership weights at the first and last splits without assuming matching branch names. A single group yields constant similarities and an undefined correlation. The [consensus procedure](DIAGNOSTICS.md) matches branches across rotations and reports the minimum overlap at each node. Its weights summarize the fits and play no role in scoring.

The benchmark applies the original normalized locality and 10 km rule after scoring, including the [Na Island review](../02_pacific/outputs/distance_review.tsv). The comparison's `previous` column counts original flags for the corresponding pooled Pacific or Viking group. `previous_scored` counts how many of those pairs the adaptive method scored. `flat_triggers` counts initial score crossings under the new single-population comparator, before identity and segment checks. Failure columns count overlapping reasons for missing the initial screen. The Viking background set samples earlier controls. No published label affects the fitted models.
