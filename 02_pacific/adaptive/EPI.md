# Why the Epi pair passed the segment test

**The segment test adds up evidence across chromosomes separately for each marker panel. It can pass even when the panels agree on no locations.** The pair from Burumbe and Wam Bay met all three alternative segment criteria after removing the two chromosomes where the panels agreed. Those two chromosomes alone met none. The full adaptive screen excluded the pair before the segment test.

Two follow-up tests separate the model's behavior from the evidence in the samples. [Requiring support in the same places](../../03_adaptive_kinship/LOCATION.md) prevented a pass after either shared chromosome was removed. With both chromosomes present the pair still passed the segment test. [Direct sequencing reads](EPI_READS.md) show repeated high-depth conflicts in all four stretches chosen by the two marker selections.

## Why this case stood out

[Two men buried on Epi Island](outputs/epi/people.tsv) in Vanuatu, I4096 at Burumbe and I4106 at Wam Bay, came from sites 26.7 km apart. The [archive](../outputs/pooled/roster.tsv) places them in 580–710 and 1670–1950 CE. Their closest date bounds are 960 years apart. The earlier record includes two radiocarbon measurements. The specimens have distinct skeletal and master identifiers and different recorded maternal and paternal lineages. Neither has an archive family link to the other. Their [22 chromosome mismatch ratios](outputs/epi/chromosomes.tsv) range from 0.897 to 1.017, far from the near-uniform 0.50 that would prompt review for a repeated assay.

The [original pooled Pacific analysis](../outputs/pooled/flag_comparison.tsv) flagged the pair with standardized scores of 14.73 on all markers and 10.54 on transversions. That pooled calibration also flagged every later Guam–Saipan pair. In the [regional comparison](outputs/regional/pooled/checks.tsv) the model allowed for genetic similarity common in the population. The observed differences fell 3.17% below expectation and the scores were 2.06 and 1.90. The minimums were 5%, 4.43 and 2.0 respectively. The comparison only reached the segment model because the experiment inspected earlier flags directly.

With the regional correction enabled and the chromosome percentile adjustment disabled, six cross-period pairs still passed this diagnostic. The Epi pair had the most overlap between marker sets. The [case design](DESIGN.md#first-case-and-scope-of-this-run) takes that selection as given. Only the Epi case and its controls were tested here.

## Which chromosomes mattered?

The first of the segment model's three routes requires at least 80 centimorgans (cM) of segments on all markers and 25 cM on transversions, with log likelihood ratios of at least 10 and 3.5 respectively. Both alleles must support sharing. The [other two routes](../../03_adaptive_kinship/adaptive.py) use different combinations of lengths and likelihoods. All three allow the two marker sets to identify different locations.

| Chromosomes used by the segment model | All markers, cM | Transversions, cM | Overlap, cM | Log likelihood ratios, all / transversions | Routes passed |
|---|---:|---:|---:|---:|---:|
| All 22 autosomes | 231.56 | 176.72 | 67.01 | 31.96 / 18.03 | 3 of 3 |
| All except 9 and 13 | 135.86 | 86.88 | 0 | 24.81 / 12.35 | 3 of 3 |
| Only 9 and 13 | 95.70 | 89.84 | 67.01 | 7.15 / 5.67 | 0 of 3 |

Omitting [each chromosome individually](outputs/epi/tests.tsv) also left the result positive in all 22 tests. After removing chromosomes 9 and 13 together, the [all-marker segments](outputs/epi/tracts.tsv) were on chromosomes 1, 3 and 5. The transversion segments were on 8, 18 and 19. The initial genome-wide fit, coverage threshold and genome-wide allele checks stayed fixed. The model recomputed tract evidence on the remaining chromosomes.

## How stable were the shared stretches?

![Two panels show how reversing marker selection moved overlap from chromosomes 9 and 13 to 4 and 11.](figures/epi.svg)

The initial [intersections](outputs/epi/intersections.tsv) spanned 19.36 cM on chromosome 9 and 47.65 cM on chromosome 13. Of their combined 67.01 cM, 65.54 cM appeared under all four earlier adjustment settings. The regional adjustment had little opportunity to change the result. It needs six disjoint comparison pairs per 10 cM window. [Only one of seven windows](outputs/epi/window_support.tsv) had enough support on all markers and none did on transversions. On chromosome 13 only four comparison pairs were available before the marker count requirement.

The two marker panels normally share some sites. Restricting the first panel to transitions and retaining the transversion panel left **51.03 cM** of overlap at the same locations. The comparison therefore survives separation of the two marker sets.

The segment model keeps markers at least 0.035 cM apart. Starting that selection at the opposite end of each chromosome changed which sites survived. The model then read the selected sites in the usual order. On chromosomes 9 and 13 the all-marker panel still identified stretches, while the shortfall in differences at the retained transversions inside the original intersections fell from 28.91% to 15.38%. The transversion panel identified segments only on 4 and 11. The total overlap rose to 72.52 cM with no overlap at the original positions.

Of [129 known Pacific pairs](outputs/epi/controls.tsv), 128 were scorable, 125 passed the direct segment check and 123 also showed some overlap. After reversal, 116 of those 123 retained some of the original overlap, including 96 that retained at least half. Seven lost it all. The Epi result is unusual on this measure. The controls span different relationship strengths, regions and coverage levels.

## What remains at the original positions?

Across 5,535 [jointly observed markers](outputs/epi/markers.tsv) unused by either original segment calculation in the two stretches, the observed mismatch count was 1,276 against 1,448.7 expected under the segment model. That is an 11.92% shortfall, compared with 2.83% across the remaining 359,676 unused markers. The shortfall within the two stretches was 10.42% on unused transitions and 20.13% on unused transversions. The segment model bounds each marker's expected mismatch probability and uses the pair's genome-wide scale. Its expectations differ slightly from the initial screen's chromosome-specific estimates. These markers share the fitted background and can be linked to the selected sites.

Of [190 possible Vanuatu pairs](outputs/epi/eligibility.tsv), 66 were scorable, 105 were damage-restricted and 19 lacked overlap. None of the 65 other scorable pairs reproduced half of either joint span on both panels. Comparing raw differences on the same unused positions callable in both pairs, [one of 45 pairs sharing neither man](outputs/epi/peer_summary.tsv) was at least as similar on chromosome 9 and seven of 45 were on chromosome 13. The [pair records](outputs/epi/peers.tsv) also separate the ten comparisons sharing each man. Only I4096 represents early Vanuatu, so every comparison that excludes him loses the time contrast.

The men show extra similarity in parts of the genome. The segment rules explain why the pair passed even when the locations supported by both panels changed. These observations cannot distinguish a specific inherited stretch from older population sharing or measurement effects. The date gap excludes a recent close relationship on the recorded chronology.

## What remains unresolved on Epi?

The [chromosome tests](outputs/location/epi.tsv) now fail when chromosome 9 or 13 is removed. The other chromosome supplies only 47.65 or 19.36 cM respectively. Removing both leaves zero shared length. Those two chromosomes alone still fail the original likelihood requirements, so other chromosomes contribute to the positive result on the whole genome.

Using disjoint marker sets leaves 51.03 cM and passes. Reversing the direction of marker selection leaves 72.52 cM and passes on chromosomes 4 and 11, entirely outside the original intersections. The location check addresses agreement between panels at a fixed selection of markers. It does not establish that the same stretch recurs across selections. Keep it as a diagnostic while assessing that sensitivity. The current evidence offers no basis for using it alone to recover relatives missed by the initial screen.

## Reproduction

Use the [pooled regional fit](../../03_adaptive_kinship/REGIONAL.md#reproduction-and-records) and the [same public inputs](outputs/epi/inputs.tsv). The diagnostic checks the frozen background and reproduces the original pair summaries before running the sensitivity tests. The disjoint test retains the transversion model and uses the all-marker scale for transitions. The chromosome tests change only the chromosomes contributing segment evidence. The regional support check reproduces the stored multipliers from the original peer selection.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
map=../work/v66.p1_2M_compatibility.aadr.patch.PUB.snp
nice -n 15 python3 -B epi_case.py --snp "$map"
python3 -B epi_location.py
python3 -B epi_figure.py
python3 -B -m unittest -q
python3 -B verify.py
```
