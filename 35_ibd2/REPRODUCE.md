# Reproducing Study 35

## Check the saved evidence

Run these commands from the repository root. The first uses only Python
3.11 or newer and the tracked files. It checks the input ledger, rebuilds
the cohort and summaries, compares the original two-state likelihoods,
checks both maps and verifies the numerical decisions. The second checks
the numerical kernel against exhaustive enumeration, including a
chromosome without observations. It also tests the simulator's single-site
mismatch rates. It requires NumPy, GCC and a C++17 compiler.

```sh
python3 -BS 35_ibd2/verify.py
OPENBLAS_NUM_THREADS=1 python3 -B 35_ibd2/test_model.py
(cd 35_ibd2 && sha256sum -c checksums.sha256)
```

The [design](DESIGN.md) preceded scoring. The [additional checks](CHECKS.md)
followed the primary decisions. The figure uses the saved probabilities
and simulation summaries. Rebuild it with Matplotlib using
`python3 -B 35_ibd2/figure.py`.

## Repeat the fits from public inputs

The [main ledger](outputs/inputs.tsv) carries forward the first four
[AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) hashes from Study 3.
The last three rows give the prepared genotype archive, SNP map and
regional fit hashed during this experiment. The original multigigabyte
genotype source was unnecessary for this replay. To rebuild these
intermediates, use the [Study 3 public workflow](../03_adaptive_kinship/METHOD.md)
in a separate checkout, then run `regional.py --snp "$map" --studies viking`
from that study with the same map. The prepared archives are
`work/viking.npz` and `work/regional/viking.npz` there.

The [diploid ledger](outputs/diploid_inputs.tsv) identifies the two
imputed Polish chromosome files (`ch3.h5`, `ch4.h5`) from
[Study 1](../01_viking_age_pilot/stage3_clusters2_3_polish_validation.py)
and the [1000 Genomes](https://doi.org/10.1038/nature15393) reference
used for European allele frequencies (`meta_df_all.csv`, `chr3.hdf5`,
`chr4.hdf5` from the 1240k HDF5 panel). The Polish data are from
[PRJEB48333](https://www.ebi.ac.uk/ena/browser/view/PRJEB48333).
Only the supplementary replay uses these files. It reads archived
genotype probabilities and performs no imputation.

Set `VIKING`, `REGIONAL` and `SNP` to the three prepared files,
`POLISH` and `REFERENCE` to the diploid directories, and `GP_PYTHON`
to a Python executable with h5py and NumPy. The primary run used
NumPy 2.5.5. The diploid replay used h5py 3.16.0 and NumPy 2.4.6.
The following writes into a new temporary directory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd 35_ibd2
mkdir -p work
run=$(mktemp -d work/repeat.XXXXXXXX)
nice -n 15 python3 -B run.py --archive "$VIKING" --snp "$SNP" \
    --regional "$REGIONAL" --work "$run/data" --out "$run/outputs"
nice -n 15 python3 -B checks.py --snp "$SNP" --work "$run/data" --out "$run/outputs"
nice -n 15 "$GP_PYTHON" -B diploid.py --snp "$SNP" --inputs "$POLISH" \
    --reference "$REFERENCE" --out "$run/outputs"
python3 -B summarize.py --out "$run/outputs"
diff -qr outputs "$run/outputs"
```

One low-priority worker took 28.8 seconds for the first main run, with
a peak resident size of 3.34 GiB. The paired masking and coordinate
checks took 4.5 seconds and the diploid comparison took 3.8 seconds.
A second run from the prepared inputs reproduced all 24 tables byte
for byte. Different toolchains may change the last decimal places.

## Reading the tables

* `cohort.tsv` keeps the two primary assays, identifiers, specimen
  codes, sex, locality, lineage labels and chromosome summaries.
  `omissions.tsv` lists 21 pairs with unspecified or malformed first-degree
  labels. No selected pair triggered an identity hold. Seven comparisons
  rely on distinct laboratory IDs where an independent skeletal code is
  missing. The source contains inconsistencies. For example, GRO015 and
  GRO016 are described as both siblings and brothers despite one female
  record. ADN009 has a different mitochondrial label from its two listed
  siblings. LAK002 and LAK009 have different major Y labels. These pairs
  retain their archive classes for agreement testing. The records cannot
  independently validate every relationship.
* `masks.tsv` gives overlap before spacing, exclusions and the original
  regional mismatch ratios. All 27 pairs reproduced the original counts.
  No heterozygous observation needed removal. `observed.tsv` contains
  the two fits per pair at original coverage (draw zero) and both
  marker sets for each of 460 reduced-coverage draws. `pairs.tsv`
  averages results within each control. `controls.tsv` averages the
  within-draw ranking comparisons and gives both pair and family weights.
  Two parent–child pairs had fewer than 17,228 shared markers.
* `delta` is the sibling log likelihood minus the parent–child log
  likelihood. `two` substitutes the two-state scanner for the sibling
  model. The original Study 3 scanner compared its likelihood with zero
  sharing. Subtracting the same zero-sharing likelihood here reproduces
  its Rumin scores of 98.18 and 14.88 on all markers and transversions.
  `chr_sd` uses the population standard deviation of the 22 chromosome
  mismatch ratios, restricted to chromosomes with data. The likelihood
  differences assume conditional independence after marker spacing.
  They are sensitive to background error and residual marker dependence.
* `loco_min` and `loco_max` bound the differences after dropping one
  autosome. `consistent` counts comparisons supporting the correct
  relationship after every such omission. `right` uses the sign,
  `strong` counts correct differences reaching log(10), and
  `wrong_strong` counts errors that reach it. An AUC of 1 means every
  sibling score exceeds every parent–child score. Absolute scores
  can still favor the wrong relationship.
* `rumin.tsv` and `chromosomes.tsv` contain the case sensitivities
  and chromosome likelihoods. For independent allele flips of probability
  e in each person, the model replaces a mismatch probability p with
  q + (1 − 2q)p, where q = 2e(1 − e). These are perturbations of the
  fitted rates. The archived background already includes observation noise.
* `profile.tsv` contains the smoothed probabilities conditional on
  siblings across 3,497 one-centimorgan bins. `high_cm` counts bins
  reaching 0.80 probability for IBD2. `p2_cm` sums probabilities over
  all bins. The high-probability bins can be discontinuous. The score
  includes model interpolation across poorly observed stretches.
* `diploid.tsv` and `contrast.tsv` compare 44 archived tracts directly
  by genetic position. `coordinates.tsv`, `converted.tsv` and `maps.tsv`
  use physical positions to compare the two maps. Four tract starts
  precede the first AADR marker and use that marker's coordinate.
  The all-marker ranking AUC changed from 0.902 to 0.898.
  `replayed.tsv` reproduces the four original tracts on chromosomes 3
  and 4. `window_profile.tsv` and `windows.tsv` compare the underlying
  diploid probabilities with the two single-allele fits. Correlations
  describe spatial agreement. Neighboring bins share evidence.
* `trials.tsv` records each simulated genome on each marker set.
  `calibration.tsv` uses Wilson intervals for the fraction of correct
  signs and approximate 95% intervals for ratios of length totals.
  For the ratio r of summed numerators to summed denominators, the
  standard error is the sample standard deviation of numerator minus
  r times denominator across genomes, divided by the square root of
  the genome count and by the mean denominator. No calls leaves
  precision undefined. True sharing follows transmitted homologs even
  where parental homozygosity makes them indistinguishable. Simulated
  observations use the all-marker background on the union of retained
  positions. The separate transversion fit uses its own background.
* `masked.tsv` and `mask_check.tsv` retain the paired interventions
  and counts of corrected and newly introduced errors. `decisions.tsv`
  gives one for a passed criterion and zero for a failed criterion.
  The three columns assess relationship discrimination, localization
  in simulations and replication of the two Rumin windows.
