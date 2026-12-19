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

## Reproduce the three studies

Put the [six public files](outputs/inputs.tsv) together under their listed basenames. These comprise four files from [the Allen Ancient DNA Resource](https://doi.org/10.7910/DVN/FFIDCW) release v66.p1, [Feldman supplementary tables](https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008767-mmc4.xlsx) and [the matching Poseidon archive](https://server.poseidon-adna.org/zip_file/2026_Feldman_Oceania?archive=community-archive&package_version=1.0.0). The previous studies' published rosters and compact comparison files are part of this checkout. The extractor verifies all six digests, checks the Pacific marker alignment against the earlier record and rebuilds the matrices under `work/`. The medieval cohort follows the [registered eligibility rules](DESIGN.md). Raw genotypes and complete pair lists stay outside version control.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
public=../02_pacific/work
map="$public/v66.p1_2M_compatibility.aadr.patch.PUB.snp"
nice -n 15 python3 -B prepare_public.py "$public"
nice -n 15 python3 -B run_public.py --snp "$map"
nice -n 15 python3 -B run_public.py --snp "$map" --replay
python3 -B figure.py
python3 -B -m unittest -v
python3 -B verify.py
```

With local copies of all six public files, one measured run took 12 seconds for preparation, 56 seconds for scoring without cached moments and 53 seconds for replay. These wall times depend on hardware and load.

The replay strips roster fields except the two identifiers, role and damage restriction. It bypasses the moment caches, recomputes all fits and segment checks, and compares the bytes of each analysis table and the full pair file. The roster hash necessarily changes. The replay excludes the input manifest and any later comparison using study metadata. For a compact checkout, `python3 -B verify.py` uses only the standard library to check the saved panel summaries, public records, branch weights, threshold decisions, controls, replay record and figure. Run the unit tests separately to exercise the numerical routines on synthetic panels.

The [period follow-up](PERIODS.md#reproduction) provides separate commands to reproduce the early and later fits, compare them using pooled marker frequencies, and inspect exclusions at each step. The replay above covers the three original adaptive panels.

The [regional comparison](REGIONAL.md#reproduction-and-records) reuses those three panels and the two independent period fits. It tests interval-specific expectations and the segment model's chromosome percentile adjustment separately. These experiments leave the default screen unchanged.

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
