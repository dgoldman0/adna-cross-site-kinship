# Frozen scoring details

These choices precede affinity and held-out scoring. The input audit showed
that one of the two extra areas lacked non-target coverage and that the shared
imputation sites matched direct capture targets.

* Apply the four-observation rule across every period and area of the current
  comparison. Use all eligible raw transversions on chromosomes 1–18 for its
  criterion. Report separate chromosome and target splits. The nine-area
  sensitivity may therefore use fewer sites than the primary comparison.
* Use all aligned transversions including masked sites for the imputed scores.
  Exclude a terminal 0.5 cM from either chromosome end. Use the same donor
  frequency bands, endpoints and pairs across conditions. Score raw available
  frequencies both on these endpoints and across all qualifying target sites.
  Compare adding nearby raw non-target sites to all available targets, and
  separately to imputed endpoints. Never expose masked target observations in
  the predictor. For the imputed plus nearby comparison average the two
  frequency scores in proportion to the contributing site counts.
* Give each eligible site or pair equal weight. A second rare-marker analysis
  gives the rare and common pair scores separate standardized coefficients
  on top of the joint frequency baseline. Report a linkage-only score and
  compare the addition of phase directly with its removal. For the subtraction
  control leave the original frequency scores unchanged. Average panels at the
  score level. Compare the change in the two panels' predicted rankings directly.
* Within each fold use a free intercept and training-set means and population
  standard deviations for the explanatory variables. The penalty adds one to
  each diagonal of the standardized predictors' cross-product. A positive
  gain means more agreement than the same fold's frequency-only forecast.
  For chromosome omissions keep the criterion fixed. Also check removing each
  early and late region together, retaining the same site support and centering
  the score matrices again. The independent unit is limited by the number of
  sampled areas and chromosomes.
* For calibration average probabilities over people and sites with known
  observations. Orient both panels by the same pooled minor allele. Compute
  squared errors and count observations separately by allele. Measure the
  projection of changes in posterior means on the direction of donor-frequency
  changes. Also examine the coefficient after conditioning on the known
  allele, comparing pooled error to decide whether changes matter. The proxy
  for phase uses posterior mean dosage fractions plus the product of the
  heterozygote probabilities times the sign of the phased double heterozygote,
  divided by four. It cannot recover the unknown joint posterior from marginal
  probabilities. A zero sign contributes zero. All these checks use the same
  ancient samples and establish no independent replication.
