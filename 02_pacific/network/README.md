# Family connections on Guam and Saipan

**The recorded network suggested 108 pairs to compare. Three pairs shared a stretch with a mutual relative at the same position in all three marker scans.** Two pairs were buried on Guam and one on Saipan. Neither of the earlier adaptive screens advanced any of the three to a segment test. These observations identify comparisons worth checking. Their exact family relationships remain open.

[Open the offline network explorer](outputs/explorer.html) in a browser. It includes all 120 people, their recorded relatives, the suggested comparisons and the chromosome maps. Choose a person and a pair to examine the three DNA comparisons. The example buttons open the two earlier cases and the most informative family comparisons for the two people buried on different islands.

The [three-person follow-up](../../08_joint_pedigrees/README.md) withholds one relationship on each island and compares competing family trees. It tests how much the middle person contributes when the two endpoints have little or no directly comparable DNA.

## How a recorded relationship helps

If two people each share a stretch with a third person, the intersection gives a place to look in their own comparison. The search ranks pairs by the number of contacts with overlapping stretches, the longest overlap and then the number of shared contacts. Only after ranking does the search compare the proposed intervals with the direct measurement. At least 4 centimorgans (cM) and overlapping physical coordinates must remain across the three comparisons. Two relatives can match different chromosome copies in the same person. Even a three-way overlap leaves that ambiguity.

Of the [108 suggestions](outputs/suggestions.tsv) from recorded links, 106 had at least one proposed interval. The direct comparison covered at least 4 cM of a proposed interval for 82 pairs. We then asked whether all three comparisons agreed in separate scans of transitions and transversions, two disjoint classes of DNA changes. Three pairs retained at least 4 cM in the same place in the full scan and both separate scans.

| Suggested pair | Island | Shared relative for the longest recurring interval | Search rank | Total for the suggested pair | Overlap in all scans |
|---|---|---|---:|---:|---|
| I24567 and I24612 | Guam | I24574 | 10 | 490 cM | 8 cM on chromosome 2 |
| I24574 and I24594 | Guam | I24525 | 23 | 449 cM | 18.5 cM on chromosome 14 |
| I24512 and I24515 | Saipan | I24608 | 72 | 69 cM | 25 cM on chromosome 8 |

The two longer recurring intervals survived a 12 cM minimum. The [earlier screen records](outputs/comparison.tsv) show that one of the 108 suggestions reached the segment test in the pooled and later adaptive screens. That pair, I24348 and I24499, shared 484 cM on the present archive scale. Its three-way overlap did not recur in both marker subsets. The two approaches lead to different follow-ups. This comparison cannot establish which finds more genuine relationships.

For a [supplementary local comparison](outputs/local_contacts.tsv) we kept each pair’s contacts fixed, replaced one endpoint at a time and measured the largest three-way overlap across those contacts. For the two Guam pairs, none of 21 other family representatives matched their full-marker result in either direction. For the Saipan pair the corresponding count was zero of 30 in each direction. Across all 108 suggestions, 48 reached the highest 5% of local comparisons in both directions. That many high ranks are plausible when the tested people already share a relative and the substitutes come from other families. These ranks describe contrast with the local background.

## What happened to the two earlier cases

**The woman from Guam and the man from Saipan.** I24575 and I24607 ranked first among 3,375 inter-island comparisons at 182 cM. A 22.5 cM stretch on chromosome 15 recurred in both marker subsets. The earlier [exploratory read scan](../adaptive/MARIANAS.md) covered part or all of each of the six archive stretches. The Guam library fell short of the original identity count for that read analysis.

The woman has no recorded relative among these 120 people. The man has one, I24507. Adding their proposed link led the builder to suggest a comparison between the woman and I24507. The direct comparison found 110.5 cM elsewhere. No interval was common to all three people. When we checked the original pair against all 118 others, five had a three-way overlap, the longest 27 cM with I24604 on chromosome 2. None recurred across the marker subsets.

Two other members of the man’s family group supplied the strongest inter-island overlap for the woman. Given the provisional comparison with I24500, the builder suggested checking I24504 at 22–57.5 cM on chromosome 11. The withheld comparison covered the full 35.5 cM. The pair ranked 74th of 110 suggestions in this scenario. The overlap itself ranked fourth among 5,475 trios with a measured recorded pair on one island and a third person on the other. The transition scan recovered 48 cM there. **None of the three transversion scans called a stretch at that position.** The man I24607 falls outside this trio.

On their respective islands, the woman and the man each shared a stretch with another recorded family. For each person, just one comparison with a pair outside their own family group showed a three-way overlap at the same position in all three scans.

| Person | Recorded pair on the same island | Interval common to all scans | Other families matching the full-marker result |
|---|---|---|---:|
| I24575 on Guam | Brothers I24261 and I24529 | Chromosome 15, 77.5–90 cM | 0 of 20 |
| I24607 on Saipan | Mother and son I24569 and I24593 | Chromosome 3, 71.5–107 cM | 0 of 29 |

The Guam interval falls inside the longer inter-island call on chromosome 15. The part of that inter-island call reproduced by the separate marker sets ends at 69.5 cM, before the overlap with the brothers. The 35.5 cM result for the Saipan mother and son concerns chromosome 3. It supplies no confirmation of the chromosome 11 lead.

**The two people buried at Anaguan.** On the common reference I24591 and I24592 shared 587.5 cM, the largest total among the 971 Saipan pairs without a direct archive annotation. Five of their 16 stretches recurred across marker sets. The earlier [Saipan study](../adaptive/PEDIGREE.md) measured 599.5 cM with a Saipan-only reference and 866 cM from sequencing reads. These estimates use different reference samples or observations. Neither person has a recorded relative in the sample. No third person shared a qualifying three-way overlap with them in the full scan. A search starting only from recorded contacts would miss this pair.

## How much the network can resolve

The [recorded graph](outputs/panel.jsonl) contains 2,335 stretches for 109 of 110 recorded pairs. I25188 and I25191 remain in the [relationship table](outputs/relationships.tsv) with no qualifying archive stretch. Hiding each relationship in turn left 24 pairs without a shared contact. Of the 86 pairs with a contact, 84 supported a proposed position in the withheld comparison and 45 did so across all marker sets. These [controls](outputs/controls.tsv) test the search after the measurement model used family information to select its references.

The wider search temporarily allows one observed comparison to a person outside a recorded pair and checks the remaining side. Every eligible third person receives the same test in each direction. Each row counts once per recorded pair and third person. A trio containing several recorded pairs can contribute several rows.

| Recorded pair and third person | Comparisons | Three-way overlap on all markers | At the same position across all three scans |
|---|---:|---:|---:|
| Different islands | 5,475 | 254 | 0 |
| Same island, different family groups | 5,524 | 806 | 10 |
| Same family group | 1,863 | 889 | 100 |

The transversion scan found at least one stretch in 95 of 110 recorded pairs and only 101 of 3,375 inter-island pairs. Of the 254 inter-island trios with a full-marker overlap, none had a transversion stretch anywhere on all three sides. The cross-island test therefore lost support before the interval boundaries were compared. A failed transversion test leaves the cause unresolved. The [counts by threshold](outputs/summary.tsv) include the separate scans and two provisional pairs.

The [local comparisons](outputs/trios.tsv) match coverage on both sides of each recorded pair. The [second comparison](outputs/maxima.tsv) lets every person use their strongest overlap with any eligible recorded pair on the comparison island. None of 21 coverage-matched Guam representatives reached the woman’s 35.5 cM maximum across the 19 Saipan pairs. Within their own islands, 9 of 21 Guam representatives and 1 of 30 Saipan representatives matched or exceeded the respective maxima of I24575 and I24607. Selection among many families matters. The small number of distinct families, related observations and prior examination of the leads limit these comparisons. A rank gives no probability of a pedigree or a direction of travel.

## Inputs and reproduction

The [design](DESIGN.md) distinguishes the earlier exploratory replay, the full scan and the later substitution analysis. The [120 primary records](outputs/people.tsv) include 75 people from Guam and 45 from Saipan. The [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) records 91 relationships on Guam and 19 on Saipan. [Liu et al.](https://doi.org/10.1126/science.abm6536) list 109 directly in [Table S33](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2022_Liu_Science_Micronesia_Supplement_OnlineTables.zip). For the other pair the archive records brothers I24499 and I24503. Table S33 identifies each as a son of I24297. The family groups used for reference selection include both inferred and recorded links. The graph admits only measured links of directly recorded relatives. Contextual dates support no order of inheritance here.

The [input register](outputs/inputs.tsv) records the public data, earlier tables, matrix and pinned [Genetic Network Discovery release](https://github.com/dgoldman0/genetic-network-discovery/tree/19d26cbef83d5f78c41d077c21509c993d71fb00). The package digest covers the sorted Python files in `genetic_network`, concatenating each file name, a zero byte and the binary SHA-256 digest of its content. The application uses the builder's undirected shared-contact search. Its historical panel needs no modern participants. The measurement rules come from the Pacific study. No result here modifies a shared work register.

The [archive scan](measure.py) repeats the [two-island reference procedure](../adaptive/MARIANAS.md) with each tested family excluded. It keeps one allele per marker, the same 22 autosomal maps and the 8 cM minimum. The [pair table](outputs/pairs.tsv) includes zeros for completed scans. The [identity table](outputs/identity.tsv) stores mismatches divided by marker counts per chromosome and the range after normalization to local medians. No pair triggered the identity guard. The [segments](outputs/segments.tsv) and [three-way intervals](outputs/overlaps.tsv) retain original GRCh37 physical and genetic coordinates. Only the search panel uses [constant offsets](outputs/map.tsv) on chromosomes 8, 17 and 21 to keep genetic coordinates nonnegative.

In the tables, `all`, `ts` and `tv` refer to all markers, transitions and transversions. The `split` column requires the two separate scans to overlap. The `all_split` column also requires the full scan at the same position. Each length is the longest intersection for that test, so separate columns may refer to different intervals. The [shared contacts](outputs/witnesses.tsv) show the strongest prediction per contact. The [read comparison](outputs/read_comparison.tsv) measures overlap with earlier observations of the same specimens. Checks on disjoint markers still share specimens, population history and linked positions. Independent replication and priority in the wider literature remain open.

Run from this directory. The saved tables, tests and self-contained viewer require no data downloads. Verification uses the Python 3.11 standard library, reconstructs the graph on unshifted coordinates and checks the generated viewer.

```sh
python3 -B -m unittest -q
python3 -B verify.py
```

To rebuild the graph from the saved archive measurements, set `BUILDER` to a checkout of the linked release and `LIU` to the published supplemental ZIP file. Use a fresh output directory. To use the network builder directly, the last command below runs from that checkout. The example requests a list of possible external checks and never executes them.

```sh
python3 -B build.py --scan outputs --builder "$BUILDER" --liu "$LIU" --out work/rebuilt
python3 -B verify.py --out work/rebuilt
diff -qr outputs work/rebuilt
panel="$PWD/outputs/panel.jsonl"
mkdir -p work
printf '%s\n' '{"review":{"version":"1","modes":["all","transversions"]}}' > work/review-methods.json
methods="$PWD/work/review-methods.json"
review="$PWD/work/review"
(cd "$BUILDER" && python3 -B -m genetic_network reconsider "$panel" --methods "$methods" --out "$review")
```

For a fresh measurement, first prepare the [public Pacific matrix and reference families](../adaptive/README.md#reproduction). Use the toolkit environment with NumPy, SciPy, pysam and G++. Set `SNP` to the public 2M map in the input register. This step does not read sequencing alignments. Use `--scan work/scan` in the build command above. The eight-worker measurement took 25 seconds on GEEKOM. A four-worker replay took 30 seconds and reproduced the three measurement tables byte for byte.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -B measure.py --snp "$SNP" --workers 8 --out work/scan
```
