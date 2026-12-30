# Study 82. Follow-up on chromosome phase at 200 generations

The original [design](DESIGN.md) specified a primary sparse test at 100 generations. The first evaluation found 188 recoveries with the full model versus 193 at individual sites. At 200 generations, complete phase gave 1,410 versus 1,173. The latter was one of several diagnostic comparisons. This separate test follows that observation. It leaves the primary outcome and all original comparisons in place.

Use fresh network seeds 6000 through 7919. Retain the same donor partitions and markers. Regenerate 384 training, 768 calibration and 768 evaluation networks, refitting all models and thresholds. Use 100 generations per side, eight people per community, family turnover as the target and the other four layouts for specificity as before. Retain the maximum false-score rule, five-point improvement criterion, 5% false-search limit and paired calibration and evaluation bootstrap. The principal replication is Changing versus Sites with full phase. Require a gain of at least five points, a lower 95% bound above zero and acceptable error for both models. Check the gain against random phase and marker shuffling. For attribution compare Pairs with Blocks, Changing with Pairs and Changing with Fixed. Also compare the short and long windows.

Use the same underlying genotypes for six observation conditions. Reuse all available sparse call masks, keeping the same paired assignments across conditions.

* Observe both copies at all markers and keep their phase. The original phase control exchanges copies independently with probability one half at each person and marker.
* Repeat the observation after independent copy exchanges at 10% and 25% of sites. Use nested draws, preserving both alleles in each person. A swap at a homozygous site has no effect. Require the site-only predictions to be identical in all three conditions.
* Observe both copies only at the sites visible in the sparse masks. Keep phase and add an independent 0.5% error per observed copy. Compare the two copies within each person after random exchanges as a control.
* Observe a single copy consistently along each chromosome at the same masked sites, with 0.5% error. Finally, take a fresh copy choice at each marker with that same error and mask, the ordinary sparse observation.

These are artificial perturbations. The percentages are neither estimates of historical phasing quality nor clinical error rates. The contrasts bound the consequences of observing fewer sites, fewer copies or inconsistent phase under the stated masks. They cannot establish whether imputing missing observations will produce comparable results in actual ancient material.
