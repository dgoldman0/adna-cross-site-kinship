# Which Abaco burials share DNA on chromosome 7?

**The strongest match in the selected stretch is between Imperial Lighthouse Cave and Bill Johnson's Cave.** It persists when we restrict the comparison population to the Bahamas and when we use only markers less susceptible to ancient DNA damage. The link from Bill Johnson's Cave to Hope Town is more sensitive to the choice of population. The third pair, Imperial Lighthouse and Hope Town, lacks consistent support here.

If both links reflect inheritance, **different copies of chromosome 7 in the Bill Johnson's Cave individual fit the data best**. This distinction matters because two people can each match a different copy in a third person without sharing a copy with one another. A match confined to the cave pair remains a plausible explanation. The evidence supports keeping the leads open. It cannot establish a single recent family, the degree of a relationship or a route between islands.

## What the reads show

The [original continental and Caribbean scans](../continent/README.md#the-abaco-comparison) identified the same 12-centimorgan (cM) interval from 122.73 to 134.73 cM. We fixed it before examining the reads. The [registered comparison](DESIGN.md) used allele frequencies estimated from 193 Caribbean individuals and repeated the calculation with 23 Bahamian individuals. Both groups exclude the seven people in the read study and their inferred families. Each remaining family contributes at most one person.

The table gives the number of other 12 cM windows in the same pair with an equal or higher sharing score per 100 markers. We used all 251 complete windows on the other 21 autosomes. A smaller number indicates more unusual sharing in the selected window. Transversions are the subset of base substitutions less sensitive to the most common ancient DNA damage. The [full results](outputs/windows.tsv) give both backgrounds and the individual scores.

| Pair | Caribbean, all markers | Caribbean, transversions | Bahamas, all markers | Bahamas, transversions |
|---|---:|---:|---:|---:|
| Imperial Lighthouse and Bill Johnson's | 3 / 251 | 2 / 251 | 1 / 251 | 2 / 251 |
| Bill Johnson's and Hope Town | 17 / 251 | 71 / 251 | 18 / 251 | 56 / 251 |
| Imperial Lighthouse and Hope Town | 26 / 251 | 75 / 251 | 24 / 251 | 78 / 251 |

The [cave comparison](outputs/pair_scores.tsv) used 537 markers, including 87 transversions, under the Caribbean frequencies. Its score favored one shared copy over independent draws under all four conditions. Bill Johnson's and Hope Town scored positively with all markers, but their transversion score changed sign with the reference population. Imperial Lighthouse and Hope Town scored negatively on transversions with both populations. The original search selected this interval. The window counts describe the strength of that selected result and cannot give a probability of kinship.

The evidence elsewhere differs. The original cave pair's second interval, on chromosome 11, also scored positively on both marker sets with both references. So did the wider chromosome 7 span and intervals on chromosomes 1 and 2 for Bill Johnson's and Hope Town. For Imperial Lighthouse and Hope Town, intervals on chromosomes 8 and 14 scored positively under all four conditions. The original scans found their strongest window in only 5 of 20 marker selections across the Americas and 2 of 20 in the Caribbean. The rule required at least 11 of 20. These checks reuse preselected regions. The earlier stability decisions stand.

## Did all three carry one shared copy?

We compared six explanations at positions covered in all three people. These allow independent draws, a match limited to any one of the three pairs, a shared copy across all three or two different copies in the Bill Johnson's Cave individual. The [scores](outputs/trio.tsv) sum the natural log of the relative likelihood at each marker. Higher scores indicate a better fit within a row. Neighboring markers are correlated. Differences between scores do not give posterior odds.

| Reference and markers | Sites | Different copies | One copy across all three | Best single pair, the two caves |
|---|---:|---:|---:|---:|
| Caribbean, all | 473 | 44.95 | 22.31 | 23.37 |
| Caribbean, transversions | 74 | 7.45 | −0.05 | 7.35 |
| Bahamas, all | 361 | 52.89 | 42.61 | 32.59 |
| Bahamas, transversions | 66 | 9.70 | 3.81 | 8.13 |

The different-copy explanation led in all four comparisons and in three of the four consecutive 3 cM portions with all markers and the Caribbean reference. It therefore met the [registered rule](outputs/joint.tsv). The Caribbean transversion result separated it from the cave pair alone by just 0.094 log units. In a subsequent [sensitivity check](outputs/omit_quarter.tsv), dropping each quarter in turn preserved the different-copy lead on all markers. With Caribbean transversions it led in only two of the four omissions. The last quarter supplied much of the evidence. The reads cannot trace a continuous inherited copy through three people.

Under the Caribbean reference, almost all the usable sites in the cave comparison contributed to the original searches. Only two of the 537 usable positions had supplied no pair observation to either original search. Neither was a transversion. Bill Johnson's and Hope Town had 76 such positions, short of the required 100. The third pair supplied 156, including 36 transversions, and still scored negatively on both sets. The [Hope Town capture run](outputs/runs.tsv) differs from the shotgun assay used in discovery, but both came from the same laboratory library.

## Three burials at different dates

The original search identified two comparisons involving the individual at Bill Johnson's Cave. All three people have direct radiocarbon dates. The [recorded intervals](outputs/context.tsv) overlap only for the two sites 4.5 km apart. Imperial Lighthouse Cave lies about 73 km from Bill Johnson's Cave and 77 km from Hope Town, using the reported coordinates.

| Person | Recorded site | Direct date range | Central estimate |
|---|---|---:|---:|
| A · I13320 | Imperial Lighthouse Cave, Great Abaco | 1033–1159 CE | 1100 CE |
| B · I14875 | Bill Johnson's Cave, Lubber's Quarters | 772–973 CE | 877 CE |
| C · I14922 | Hope Town, Elbow Cay | 893–994 CE | 947 CE |

[Fernandes et al., Supplementary Information, pp. 22–23](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2020_FernandesSirak_Nature_Caribbean_Supplement.pdf) describe a child aged approximately 5–10 years at Imperial Lighthouse Cave, isolated human fragments at Bill Johnson's Cave and a woman aged approximately 21–25 years at Hope Town. The genetic records identify A and B as male. The [sample records](outputs/assays.tsv) distinguish skeletal identifiers, libraries, sex and available lineages. None of the three pairings occurs in the archive family annotations, the published autosomal relationships in Table S5 or the male X chromosome comparison list in Supplementary Data 13.

The [Allen Ancient DNA Resource, release v66.p1](https://doi.org/10.7910/DVN/FFIDCW) combines two determinations for Hope Town. The original study reported 895–1023 CE for one of them and mentioned possible reef fish consumption in this individual when discussing calibration. We retained the archive's combined interval. Within the recorded ranges, Imperial Lighthouse Cave is 60–387 years later than Bill Johnson's Cave and 39–266 years later than Hope Town. The central estimates differ by 223 and 153 years. A recent family interpretation has to accommodate these separations between the dated remains. They supply neither probabilities nor a count of generations.

## What other Bahamian people share

The earlier searches supported the same 12-centimorgan window under both marker selection methods for [32 pairs in the Americas and 14 in the Caribbean](outputs/recurrence.tsv). In each search, three involved Bahamian participants. Two were the selected Abaco comparisons. The third was the recorded pair of relatives at Sanctuary Blue Hole on Andros. These counts include the controls and reuse the original discoveries.

The original ranking of the two cave samples drew on just two comparison pairs from the Bahamas in each fit. We instead held each Abaco person fixed and substituted one of 23 other Bahamian people for the proposed partner. For each comparison we counted differences at exactly the same positions in all three archive records. This equalizes the available DNA within each comparison. The positions can change from one comparison to the next.

| Person held fixed | Proposed partner | Others closer on all markers | Others closer on transversions | Additional ties on transversions |
|---|---|---:|---:|---:|
| Imperial Lighthouse | Bill Johnson's | 0 / 21 | 1 / 22 | 0 |
| Bill Johnson's | Imperial Lighthouse | 1 / 21 | 1 / 22 | 2 |
| Bill Johnson's | Hope Town | 1 / 20 | 2 / 22 | 2 |
| Hope Town | Bill Johnson's | 1 / 20 | 3 / 22 | 1 |
| Imperial Lighthouse | Hope Town | 3 / 22 | 5 / 22 | 3 |
| Hope Town | Imperial Lighthouse | 3 / 22 | 5 / 22 | 1 |

The [counts](outputs/local_rank.tsv) exclude comparisons with too few sites. One additional all-marker tie occurred for Imperial Lighthouse against Hope Town. This makes the two original links locally interesting, especially the cave pair. Because the search selected the interval using these data, the counts cannot estimate how often an unrelated pair would pass the search.

One [woman from Preacher's Cave on Eleuthera](../continent/outputs/people.tsv), PC537, accounts for all three closer all-marker comparisons involving the two selected links. Her direct dates of 892–1022 CE overlap both earlier Abaco ranges. Her largest advantage was against Hope Town when paired with Bill Johnson's Cave. Across the same 611 sites, she differed at 111 and Hope Town differed at 133. An advantage at least that large occurred in [40 of 251 other 12 cM windows](outputs/eleuthera.tsv). With transversions alone, her advantage at the chosen position fell to one difference in 98 sites. This exploratory result gives little reason to single out a fourth relative.

## Maternal lineages across the islands

We compared both the interior of the mitochondrial sequence (bases 577–16,023) and all positions with reliable calls in both people. The [mitochondrial comparison](outputs/mt_pairs.tsv) covered 24 Bahamian people and the two Dominican controls. All 26 passed the [split-read check](outputs/mt_quality.tsv), with zero disagreements across at least 13,185 jointly called interior bases per person. Of 325 pairs, 300 supplied the required coverage. The two sets of known relatives differed at 30 and 31 interior positions, consistent with their distinct maternal labels.

| Abaco comparison | Different interior bases / jointly called | Differences across all jointly called bases |
|---|---:|---:|
| Imperial Lighthouse and Bill Johnson's | 8 / 14,484 | 10 / 15,531 |
| Bill Johnson's and Hope Town | 9 / 14,484 | 11 / 15,541 |
| Imperial Lighthouse and Hope Town | 1 / 15,415 | 2 / 16,508 |

Imperial Lighthouse and Hope Town both carry the maternal lineage label B2e. They differ at mitochondrial positions 200 and 10,646. The [indexed recount](outputs/mt_checks.tsv) found unanimous reads at both positions in each person, with depths of 24 and 272 at Imperial Lighthouse and 42 and 226 at Hope Town. [Fernandes et al., Supplementary Data 9](https://doi.org/10.1038/s41586-020-03053-2) also distinguish these two positions. All observed mitochondrial differences among the three are transitions. A transversion-only comparison would have missed them.

Four other individuals matched Imperial Lighthouse at every jointly called mitochondrial base. They came from Andros (I13559 and I13560), Long Island (I13737) and Moore's Island (I14923). The comparisons covered 16,261–16,508 bases each and excluded insertions and deletions. Such agreement across islands limits what even a perfect match at observed bases can say about recent kinship. A mitochondrial difference leaves relationships through other lines of descent open.

## Paternal markers, identity and controls

The archive gives Q-M3 for Imperial Lighthouse and Q-L54 for Bill Johnson's. Supplementary Data 9 reports the derived Y chromosome marker M3 for both and M907 for Bill Johnson's. The [filtered nuclear alignments](outputs/y_sites.tsv) contain just one supporting M3 read per person and no qualifying reads at M907. Neither site reached the three-read minimum. The difference in archive labels cannot resolve a paternal connection.

Each of the [seven capture samples](outputs/identity.tsv) agreed most closely with its own archive record, with agreement ranging from 98.33% to 99.94% at unanimous sites covered by at least two reads. The lower figure is the Hope Town capture versus shotgun comparison. All [35 indexed recounts](outputs/recounts.tsv) matched the streamed counts. The [22-autosome profiles](outputs/profiles.tsv) show no near-duplicate Abaco pair. Both [recorded pairs of relatives](outputs/controls.tsv) had fewer genome-wide mismatches relative to expectation than the median of the 16 cross-group comparisons on both marker sets under both references.

The first-degree pair from Atajadizo also scored positively in the chosen window under all four conditions. The second-degree pair from Andros had a slightly negative transversion score with Bahamian frequencies. Of the other 16 cross-group comparisons, none scored positively on both marker sets using Caribbean frequencies and two did with Bahamian frequencies. These comparisons have unknown relationships. They cannot calibrate a false-positive rate.

[Supplementary Data 12](https://doi.org/10.1038/s41586-020-03053-2) reports long stretches where both chromosome copies were alike in Imperial Lighthouse and Hope Town. At the selected interval [differences between reads from the same person](outputs/within.tsv) were above each person's median elsewhere for both of them. Bill Johnson's Cave had fewer differences than usual with all markers, but was close to the median with Caribbean transversions. This check gives no clear evidence that a lack of variation within Imperial Lighthouse and Hope Town explains the pattern.

The [reproduction guide](REPRODUCE.md) describes the public inputs, coverage requirements, likelihoods and offline checks. The [original scans](../continent/README.md) and their automatic selections remain separate from these follow-up measurements.
