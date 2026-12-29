# Study 72. Reconstructing overlooked movements between ancient communities

**Which movements of people between ancient communities can we reconstruct from unusual genetic patterns, even when the movement left little change in average ancestry?** For each proposed connection we want to identify the communities, bound the time of movement, and test which direction the evidence supports.

A match between two cemeteries supplies a lead. Suppose a distinctive combination occurs in an earlier community and in a few later burials far away. If the combination was already widespread around the later cemetery, the two observations could reflect a much older shared ancestry. The crucial comparison is how the two regions changed through time. Evidence from additional sites and chromosomes can test whether one region became more like the other while plausible alternatives remained distinguishable.

**Prepared for testing.** The [design](DESIGN.md) specifies the historical comparisons, calibration, independent tests and evidence required for a claim of migration. The preparation covers public metadata, input verification and synthetic checks of the proposed comparison. No burial has been scored, no connection has been nominated and no migration has been inferred.

## Where the archive permits a comparison

The [coverage census](outputs/coverage.tsv) counts one representative per family and separates discovery, validation and reference roles. Among 8,273 discovery representatives, 6,964 have usable locations and birth intervals no wider than 500 years. The corresponding validation count is 1,593 of 1,853. This group is concentrated in families with known genetic links. The design accounts for that selection.

| Gap between period centers | Distant pairs of site-periods | Nonoverlapping birth ranges | Earlier local comparison available | Both regions sampled in both periods | Earlier source comparison also available |
|---|---:|---:|---:|---:|---:|
| 500 years | 629,792 | 471,507 | 118,989 | 1,282 | 1,181 |
| 1,000 years | 538,709 | 538,709 | 100,251 | 195 | 195 |
| 1,500 years | 434,913 | 434,913 | 45,356 | 27 | 24 |

These [successive counts](outputs/opportunities.tsv) describe the sampling design. Of the 1,504 comparisons with validation samples from both regions in both periods, 104 lack sufficient earlier discovery samples around the proposed source. That leaves **1,400 overlapping comparisons** before checking relatedness across sites, usable DNA, alternative sources and statistical power. A gap between period centers gives the spacing of the samples. It does not date a journey.

## Reproduce the preparation

Use Python 3.10 or later. Set `REGISTRY` to the Genetic Networks checkout and `STORE` to the frozen Genetic Pattern Atlas catalog directory containing `manifest.json`. From this study directory run

```sh
python3 -B verify.py
python3 -B verify.py --registry "$REGISTRY" --store "$STORE"
```

The first command checks the tables and synthetic examples. The second also checks the pinned metadata, recomputes the counts and compares every output byte. To keep a separate replay, run `python3 -B prepare.py --registry "$REGISTRY" --store "$STORE" --out work/replay` with a fresh output directory. The three tables contain aggregate counts and [input identities](outputs/inputs.tsv). The census reads the registered file digests for the genotype bundle. Full verification of those files is a separate step in the [design](DESIGN.md#inputs-and-reproduction).

The next stage is calibration with simulated movements and negative controls. Historical scoring and source-paper review remain pending.
