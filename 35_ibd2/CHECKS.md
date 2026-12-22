# Supplementary checks after the primary analysis

The registered study found that the parent–child comparison failed in
115 of 256 simulations with long homozygous stretches in the sampled
parent. Of these errors, 72 strongly favored siblings. The two-state
scores for Rumin agreed with Study 3 after rounding. The two prespecified
local intervals failed the joint test.

Keep all three original decisions. Before calculating the following
supplementary results, fix the same simulated genomes, marker draws,
transmission counts and fitted models. These diagnostics investigate
the failure and coordinate compatibility. They cannot validate a new
classifier or establish real homozygosity.

* Replay the 256 sibling and 256 parent–child simulations from the
  homozygosity condition with both marker sets. After thinning, drop
  markers in the known affected intervals (positions modulo 100 cM
  below 20 cM on each autosome). As a comparison, remove exactly as
  many unaffected markers on each chromosome in order starting at
  50 cM modulo 100, wrapping around. Keep every original grid point,
  including missing regions. Compare paired changes in sign, strong
  errors, probability of two-copy sharing and localization. Verify
  every original unmasked score and true length before interpreting
  any difference. Perfect knowledge of the causal intervals measures
  what this intervention can do under the simulated conditions.
* Check the Rumin diploid tract coordinates against the AADR map using
  their GRCh37 base positions. Interpolate at both boundaries between
  nearest SNP coordinates on each autosome, report clamping outside
  the map and repeat the segment comparison on the converted intervals.
  The two registered test intervals remain in the original Study 3 map.
