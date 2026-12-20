# The Lchashen son and his relative in Noratus Tomb 4

**The genetic evidence favors a second-degree relationship through the Lchashen man's father.** The man buried at Noratus could have been that father's brother or another of his sons. Those two possibilities would make him the Lchashen man's paternal uncle or paternal half-brother.

[Lazaridis and colleagues](https://doi.org/10.1126/science.abm4247) identified a mother (I18483) at Noratus, her son (I18276) at Lchashen and another man (I19326) in the mother's tomb. Their [supplement, Data S1 rows 68, 86 and 87](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip) places the two men in the second- or third-degree range. Our [first comparison](../README.md#how-the-two-people-in-tomb-4-connect) used a single observed allele at each position. Here we counted the bases in the [three original nuclear capture libraries](runs.tsv) and evaluated the genetic evidence for both copies of each chromosome.

## What the two men shared

The [read scan](outputs/scans.tsv) identified **40 segments totaling 1,613 centimorgans (cM)** across 20 autosomes. The minimum length was 8 cM. Of those segments, 38 reached 12 cM and the longest spanned 125 cM. The [simulation](outputs/fits.tsv) compared the two length totals, the count at 12 cM and the maximum length jointly. Two of 31 models passed the primary compatibility test. One treats the men as uncle and nephew, the other as half-brothers.

![The observed length fits three second-degree models. The count of 38 segments reaching 12 cM exceeds the middle 90 percent of simulated grandfather and grandson counts. The uncle–nephew and half-brother models fit the combined test.](figures/pedigrees.svg)

The number of long segments helps explain the result. Simulated grandfathers and grandsons often shared about as much DNA as the two men. They usually shared it in fewer pieces. The middle 90% of simulated counts at 12 cM ran from 22 to 34 for a grandfather and grandson, 32 to 45 for an uncle and nephew and 29 to 42 for half-brothers. The grandfather model fell below the 5% compatibility cutoff in the full read scan, with a tail fraction of 0.028. It passed in the [transversion and original single-allele analyses](outputs/compatibility.tsv). The two leading relationships passed under all seven conditions.

The pair test has little power to distinguish those two relationships. Of 512 simulated uncle–nephew pairs held apart from the reference simulations, **477 also fit half-brothers**. In the other direction, **455 of 512 simulated half-brothers also fit uncle and nephew**. These [overlap counts](outputs/confusion.tsv) measure compatibility within the simulation. They give no probability that a particular family tree is correct.

## What the mother tells us

The mother and son shared 3,391.5 cM under the primary read scan. The two people buried together had no qualifying segment under either the primary scan or the transversion scan. Lowering the penalty for starting a segment from 10 to 8 produced a single [11.5 cM call on chromosome 4](outputs/segments.tsv). The other settings did not reproduce it.

On chromosome 5 the network had identified a 182.5 cM overlap between the son's two comparisons. The read scan divided the men's match into two segments, 13.5–138.5 and 166–195.5 cM. Both regions largely overlap the mother–son match, which spans 0–195 cM. The mother can share one chromosome copy with her son while the other man shares his paternal copy. Overlap alone cannot establish transmission of the same copy through all three people.

We [compared 20 histories](outputs/joint.tsv) with the three people's reads at the same positions. Each model tracks the parental copies passed down each chromosome. We integrated over the genotypes that could have produced the reads, including positions where only two people had data.

| Marker selection | Positions used | Positions with all three | Highest likelihood | Lead over second place | Lead over the best outside the paternal group |
|---|---:|---:|---|---:|---:|
| All markers | 39,652 | 26,245 | Paternal uncle | 2.450 | 46.570 |
| Transversions | 7,788 | 5,085 | Paternal half-brother | 0.363 | 22.513 |

The leads are differences in natural log likelihood. The transversion subset excludes the [characteristic C-to-T and G-to-A changes associated with ancient DNA damage](https://pmc.ncbi.nlm.nih.gov/articles/PMC3685887/). It also includes fewer observations. The two analyses therefore share evidence and differ in both marker composition and coverage.

Each analysis retained its own winner in [all 22 chromosome omissions](outputs/contrasts.tsv), including the omission of chromosome 5. Lowering the assumed read error from 1% to 0.3% and doubling marker spacing from 0.05 to 0.10 cM separately preserved the split. The result that remained stable across both marker sets was **second-degree kinship on the paternal side**. The specific relationship depended on which markers we used.

## What the dates permit

The mother's and the other man's archaeological ranges are 1250–1150 BCE. The son's range is 1450–1250 BCE in the archive and 1420–1250 BCE in the publication. These are estimates from archaeological context. The [calendar check](outputs/calendar.tsv) asks how often independently chosen burial years and ages at death leave a feasible birth year for each unobserved relative, allowing 12–60 years per generation.

The mother and son themselves impose a strong constraint. With ages at death from 0 to 100 years, the mother's earliest possible birth is 1350 BCE. A son born when she was at least 12 could have been born no earlier than 1338 BCE. Both sources extend the son's burial range earlier than that. Only 1.29% of the archive's equally weighted year and age combinations allow the known mother–son age difference. The low fraction illustrates the limits of treating broad archaeological ranges as independent uniform dates.

| Assumed ages at death | Paternal uncle | Paternal half-brother | Paternal grandfather |
|---|---:|---:|---:|
| 0–100 years | 50.5% | 57.7% | 10.0% |
| 15–60 years | 45.8% | 57.7% | 1.4% |

Each percentage uses only assignments compatible with the known mother and son. The two sources yield the same conditional fractions because they differ only in years already excluded by that relationship. Both leading histories fit either set of age bounds. These are fractions of possible date assignments under stated assumptions, independent of the genetic ranking.

## Checks and limits

All three libraries passed [identity checks against 52 archive assays](outputs/identity.tsv), with 99.82–99.85% agreement at their own checkable positions. A second counting method agreed across [five 250-kilobase windows per person](outputs/recounts.tsv). The diploid calculation recovered all [40 original joint scores](outputs/reductions.tsv) when restricted to the single-allele data. With the mother's observations withheld and one shared copy specified, the site scores agreed with the [existing pair model](outputs/pair_reductions.tsv).

The analysis used 44 other family representatives to estimate allele frequencies and 1,169 comparisons for local background. Each of the [five other recorded pairs](outputs/matched.tsv) fit at least one model in its recorded class when simulated at its own marker coverage. Four have broad second- or third-degree labels. The controls cannot validate a distinction between an uncle and a half-brother. The simulations use sex-averaged recombination, and the three-person histories omit complex pedigrees. The same libraries supplied the original archive calls and these reads. This is a refinement of the existing evidence. The [network](../outputs/panel.jsonl) retains its original seven links and published degrees.

See the [registered design](DESIGN.md) and [reproduction guide](REPRODUCE.md) for the methods, source checks and full tables.
