# Pacific kinship under the adaptive screen

The [original Pacific study](../README.md) screened two periods separately. Its [pooled follow-up](../POOLED.md) flagged every later comparison between Guam and Saipan. The [adaptive screen](../../03_adaptive_kinship/METHOD.md) learned the population background from the genotypes. It flagged none of those pairs, yet closer inspection found a possible family connection across the islands.

The [shared inheritance model](../../03_adaptive_kinship/pedigree_model.py) and its [genome scan](../../03_adaptive_kinship/pedigree.cpp) are part of the toolkit. The local programs select the people, reference groups, markers and controls for each study.

The [Pacific design](DESIGN.md) records the tests and their limits. The [cross-population benchmark](../../03_adaptive_kinship/README.md) compares performance with Viking and medieval Jewish samples.

## What the period comparisons showed

The initial adaptive fit pooled both periods. The [independent refits and analysis of missed relatives](PERIODS.md) recovered 86 of the same 128 testable controls, compared with 93 when pooled. All seven additional losses occurred in the later sample. Assigning each person to their highest-weight group placed people from both periods together in four of the five pooled groups. Only four localities spanned both periods, each with just one person in the less represented period. This sample cannot establish whether the model can recover time differences independently of geography.

The [previous pooled analysis](../POOLED.md) flagged 3,460 cross-site pairs after site review, including every later Guam–Saipan pair. All 3,460 received scores here. None was flagged among the 36,490 cross-site pairs scored. The [six original independent-screen candidates](../outputs/candidates.tsv), including three subsequently classified as local, also received scores below the required thresholds. The nine Fiji comparisons come from [Feldman et al., Table S1Q](../outputs/pooled/fiji_review.tsv).

The smallest gap between the archive mean dates of an early and a later individual is 592 years. Setting aside the [disputed date for the Guam individual I24239](../outputs/pooled/date_review.tsv) leaves zero flags among 15,970 scored cross-site comparisons across periods. The screen also flagged none of the 103 scored local comparisons across periods. No dates entered the scores.

The earlier pooled screen flagged all 128 testable relatives. The adaptive screen retained all 20 testable first-degree and all 21 second-degree archive pairs, all 11 published controls from the Pacific source study, and 41 of 76 pairs in the archive's more distant 2.5d category. One further first-degree pair lacked enough shared markers. All 35 missed pairs fell short of the 5% mismatch deficit, and 30 also missed the all-marker score threshold. Lowering the deficit threshold alone could rescue at most five of them under the other score rules.

A separate check isolates part of the effect of fitting groups. With the same masked families and new score rules, a single population sent 32 of 128 known relatives to segment checks. The fitted hierarchy sent 93. Both sent zero Guam–Saipan pairs. Several changes from the older pooled method contribute to the result, including how the spread of background scores is estimated. The disappearance of the island-wide flags alone cannot establish the value of nesting.

## Which divisions recur?

Each of three rotations uses different chromosomes to propose divisions, test them and score pairs. The three Pacific fits ended with 17, 14 and 13 groups. Their broadest division agreed closely. Correlations between rotations in the weight given to placing each pair together ranged from 0.994 to 0.995 at the first split and 0.532 to 0.864 at the final branches. The finer structure depends on the chromosomes used.

![A tree above a table of mean membership weights. Guam and Saipan have different dominant branches within the same larger division.](figures/pacific.svg)

The tree summarizes splits that recur across all three rotations with at least 75% overlap on each side. Four splits meet this display rule, leaving five groups. The last split barely qualifies at 75.1%. These are groups useful for predicting genetic differences within this sample. Their number depends on the reporting threshold. Different rotations share development chromosomes, so agreement within this panel still needs testing in other samples. Each pair's score uses its own chromosome rotation's predictions.

The locations in the figure entered after fitting. The model placed most of the weight for Guam and Saipan together at the broadest split, then gave the two sets of people different weights in the next division. The eight Indonesian samples spread across several groups. The Philippines has one individual here. That person's weights cannot characterize a country. [Individual weights](outputs/pacific/consensus_memberships.tsv) and [regional sums](../../03_adaptive_kinship/outputs/composition.tsv) describe this sample only.

## What the reads showed

The [Epi Island case](EPI.md) shows how a pair separated by at least 960 years could pass the segment test despite failing the full screen. The two marker panels initially agreed on 67.01 centimorgans. Removing both chromosomes where they agreed left enough evidence in different locations for the segment test to pass.

The [Epi capture reads](EPI_READS.md) show lower average mismatch in both sets of stretches across all nine between-person library comparisons. Yet the two men carried opposite alleles at high depth at 57 positions in the original stretches and 79 in the reverse stretches. The conflicts span 28 of 29 intervals of up to five centimorgans. Uncommon alleles showed no clear excess of sharing. The evidence weighs against a continuously shared chromosome copy across any of these stretches.

The [Saipan read analysis](SAIPAN.md) supports shared inheritance between a woman and a man buried at Anaguan. They carried no opposite homozygotes at 2,049 matched positions in a recurrent 37.05-centimorgan stretch on chromosome 2, against 39.6 expected elsewhere on that chromosome. Four more chromosomes showed very few conflicts. Parts of the longer calls on chromosomes 1 and 2 contained clusters of conflicts. A [genome-wide reconstruction and pedigree test](PEDIGREE.md) found 866 centimorgans across 18 chromosomes, consistent with first cousins or other relationships of similar closeness. Multiple ancestral connections remain possible. The first filter detected all three documented parent–child pairs, but only one fit the pedigree simulation at its own marker coverage.

A [Guam–Saipan follow-up](MARIANAS.md) found evidence of a possible family connection across 212 km. I24575 and I24607 missed the genome-wide screen in both fits but ranked first by total sharing in a separate scan of all 3,375 inter-island pairs. The read scan recovered 336 centimorgans across ten chromosomes. First cousins once removed, second cousins and several more distant connections fit the simulations. The Guam library fell short of the original sample identity requirement, so the read analysis remains exploratory.

## Testing the two pairs against recorded families

The [Mariana Islands network](../network/README.md) measured all 7,140 pairs on a common reference. I24591 and I24592 ranked first among the Saipan pairs without a direct archive entry. Neither had a recorded contact. I24575 and I24607 ranked first across the islands. Each shared a stretch with another family on their own island in both marker subsets. None of 5,475 inter-island trios with a measured recorded pair retained an overlap across the two subsets. Only 101 of 3,375 inter-island pairs had a transversion stretch anywhere. The [network explorer](../network/outputs/explorer.html) keeps these checks separate from the recorded links.

## Reproduction

The [benchmark instructions](../../03_adaptive_kinship/METHOD.md#reproduce-the-three-studies) prepare the public matrices and score the pooled panel. Run those commands in the toolkit directory. The [period comparisons](PERIODS.md#reproduction) use the same panel and fit each period independently. The [regional comparison](../../03_adaptive_kinship/REGIONAL.md#reproduction-and-records), [stability tests](../../03_adaptive_kinship/STABILITY.md#reproduce-the-experiment) and [background experiment](../../03_adaptive_kinship/BACKGROUND.md#reproduction) use multiple populations. Each case report lists its own inputs and commands.

The segment checks require the pinned Viking pilot. If the neighbouring Viking directory contains a different revision, pass the verified copy explicitly. For a copy saved with the Pacific pilot inputs, use `--pilot ../work/pilot.py` on commands that accept `--pilot` from this directory. The [toolkit](../../03_adaptive_kinship/METHOD.md) uses `--pilot ../02_pacific/work/pilot.py` from its own directory. Both paths select the same file and the same checksum check applies.

From this directory, the following commands check the saved Pacific results with the Python standard library, rebuild the pooled figure and run the numerical tests. The numerical tests use the toolkit environment, including pysam and the C and C++ compilers.

```sh
python3 -B verify.py
python3 -B figure.py
python3 -B -m unittest -q
```

Public alignments, resumable download parts and period caches stay in the untracked `work/` directory here. The shared panel matrices, regional fits and benchmark checkpoints remain in the [toolkit](../../03_adaptive_kinship/METHOD.md) work directory.
