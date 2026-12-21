# Eastern Mediterranean and Middle East family comparisons

**None of the 2,471 additional comparisons with sufficient data passed the genome-wide screen.** We also rechecked the 797 overlapping Levantine pairs in the [original study](../README.md). They remained below threshold. The result leaves the networks with no measured link between the two regions.

The search covered 561 people from the two studies. It includes people who provided genetic comparisons in the earlier research but have no place in the smaller portable networks. Only 160 of the additional comparisons involved two people in those networks. [Pair-level results](outputs/comparisons.tsv) distinguish the earlier observations from the new calculations.

| Middle East comparison | Planned | Scored | Genome-wide leads |
|---|---:|---:|---:|
| Balkans, overlapping burial ranges | 1,520 | 1,510 | 0 |
| Anatolia, overlapping ranges | 757 | 752 | 0 |
| Other Eastern Mediterranean study profiles, overlapping ranges | 24 | 24 | 0 |
| Bronze Age Levant, ranges 1–50 years apart | 120 | 120 | 0 |
| Historical Levant, ranges 1–50 years apart | 65 | 65 | 0 |
| Earlier Levantine comparisons with overlapping dates | 797 | 797 | 0 |

Thirteen pairs lacked enough shared markers. Two more involved a damage-restricted assay. Six of the overlapping comparisons also appeared in earlier Mediterranean searches. The second calculation, limited to the Middle East, Anatolia and the Levant, reached the same conclusion in 937 additional comparisons and all 797 earlier ones. Both fits excluded chromosome 18, which informed earlier searches.

## Where the evidence is thin

Among the additional comparisons, only ten put the two sites within 1,000 km of each other. Just 293 pairs had two direct dates without archive warnings. We used the reported intervals to select comparisons, including contextual dates and dates inferred from relatives. The genetic scores use neither dates nor distance. This design can detect close relatives in the sample, but leaves much regional contact and more distant shared ancestry beyond its reach.

The two closest pairs with overlapping dates connect Aktaş-Mevki in Türkiye and Ganj Dareh in Iran, about 691 km apart. Their three direct radiocarbon ranges overlap in 1480–1620 CE. The Ganj Dareh burial I1955 is millennia later than the other people from that site. Its mismatch rates with I4539 and I4540 were 100.0% and 99.7% of expectation in the larger fit. Neither approaches the 95% cutoff.

Two additional pairs reached the exploratory thresholds in the larger fit. The pair from Jagodnjak-Krčevine and Zaflah had 98.3% of expected mismatches and an overall score of 1.93. The pair from Sidon and Sayiher Di Hadiboh had 98.7% and a score of 1.56. The latter failed the allele check in the smaller fit, where a different pair from Oylum Höyük and Zaflah met only the exploratory criteria. No cross-study pair reached 4.43 overall with the required transversion score and mismatch deficit. None produced a recurrent interval. The [review table](outputs/review.tsv) includes controls and weak matches.

## What the controls recovered

The larger fit recovered 35 of 55 recorded pairs across the genome, 24 with reproducible segments. The smaller fit recovered 32 of 53, including 22 with such segments. Each of the 22 had at least one [common 12-centimorgan window](outputs/common_windows.tsv) with 11 or more votes in each set of 20 marker selections. Both fits recovered all 11 first-degree pairs across the genome and seven with reproducible segments. Recovery falls with more distant relationships, so the negative screen constrains close family links most strongly.

## Reproduction

The [design](DESIGN.md), [public sources](outputs/inputs.tsv), [roster](outputs/people.tsv) and [pair selection](outputs/plan.tsv) were registered in `12d1196`. The input check compares the byte counts in their saved text representation. The [summary](outputs/summary.tsv) gives overlapping subgroups for each fit. The [controls](outputs/controls.tsv) and [replay digests](outputs/replay.tsv) accompany the measurements. From this directory run `python3 -B verify.py` for the compact checks.

Use the [same public archive and compute environment](../REPRODUCE.md#genotype-replay) for a full replay. Set `PUBLIC` to the directory containing the four archive files. Supply unused output directories.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B -u run.py --archive "$PUBLIC" --out work/forward --workers 12
nice -n 15 python3 -B -u run.py --archive "$PUBLIC" --out work/reverse --workers 9 --reverse
diff -qr work/forward work/reverse
for file in work/forward/*.tsv
do
    cmp "$file" "outputs/$(basename "$file")"
done
```

The completed passes took 75.4 and 78.0 seconds. All ten measured tables agreed byte for byte. Reversing processing order tests reproducibility on the same data.
