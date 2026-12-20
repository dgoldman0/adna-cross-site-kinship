# Study 5 · Six-area kinship sweep

The segment test recovered **105 of 127 recorded pairs**. Sending only pairs flagged by the usual genome-wide screen to the same test would have recovered 78. All 27 additional recoveries also passed the toolkit's wider screen. Testing every eligible pair added another 13 recurring signals outside even that wider screen, all unlisted in the control records.

Three unlisted pairs from **Tibanica, Colombia**, passed the automatic selection rule in both the full and regional analyses. Among unlisted pairs across at least 10 km, only one pair from the California Channel Islands showed the same stretch in both analyses. Its support depended on the marker selection. No comparison between the six areas passed the joint segment test.

The [design](DESIGN.md) fixed the roster, direct test, refits, chronological categories and control sources before scoring. The [pair comparison](outputs/recurrence.tsv) gives dates, localities and both sets of results for every pair with a recurring stretch in either analysis. **Unlisted** means absent from the archive family fields and the added Colombian family list. Other publications may describe these pairs. Shared ancestry, sample identity and possible technical causes remain open.

## Where the scanner gained and lost pairs

We combined 591 people from the [Study 5 archive inventory](../outputs/people.tsv) and 212 from the [Colombian release](https://doi.org/10.1016/j.cell.2026.10.010). The 803 distinct primary records cover 246 locality labels and all eligible dates, including dates far outside 1000–1491 CE. Of 322,003 possible pairs, the method withheld 17,091 for insufficient shared markers, 2,102 for damage restrictions and 60 for unstable background predictions. It tested the other 302,750 directly for shared stretches. The two sources agreed in allele orientation, with an allele frequency correlation of 0.97865 at 1,236,502 sites called in at least five people per source.

| Area | People | Pairs scored within area | Recorded pairs recovered / listed | Unlisted recurring pairs | Unlisted automatically selected | Unlisted recurring at least 10 km apart |
|---|---:|---:|---:|---:|---:|---:|
| Argentina | 250 | 27,967 | 13 / 15 | 12 | 6 | 2 |
| Mexico | 106 | 5,067 | 5 / 6 | 11 | 1 | 0 |
| Peru | 72 | 2,418 | 1 / 2 | 8 | 6 | 0 |
| Bolivia | 21 | 199 | No controls | 0 | 0 | 0 |
| California | 121 | 6,694 | 4 / 7 | 51 | 0 | 8 |
| Colombia | 233 | 26,583 | 82 / 97 | 44 | 17 | 1 |
| **Total within areas** | **803** | **68,928** | **105 / 127** | **126** | **30** | **11** |

Of 233,822 pairs scored **between areas**, five Argentina–Mexico comparisons passed the initial screen. Each involved I42336 and failed the allele symmetry check. The 1,431 scored Peru–Bolivia comparisons also yielded no joint segment. We have no recorded between-area controls for estimating sensitivity at that scale.

The [adaptive model](../../03_adaptive_kinship/METHOD.md) learned genetic backgrounds without using the control list, places or dates. In the pooled analysis it lowered prediction error relative to the flat model on each of three held-out chromosome sets, both overall and for transversions. The ordinary screen requires a mismatch deficit of at least 5% and standardized scores of at least 4.43 overall and 2 for transversions. The wider screen uses 1.5 and 0.5 respectively, without that deficit requirement. We applied the same downstream segment rules across all three routes.

| Route to segment testing in the pooled analysis | Pairs sent | Recorded pairs sent | Recorded pairs with recurring stretches | Unlisted pairs with recurring stretches |
|---|---:|---:|---:|---:|
| Ordinary screen | 176 | 83 | 78 | 35 |
| Wider screen, including the ordinary screen | 5,868 | 122 | 105 | 113 |
| Every eligible pair | 302,750 | 126 | 105 | 126 |

A **recurring stretch** passes the joint all-marker and transversion test and contains a common 12-centimorgan window in at least 11 of 20 marker selections. A centimorgan (cM) measures genetic distance. Transversions are a subset of all markers. They and repeated selections test consistency on the same data. Of 314 pooled pairs passing the joint test, 231 met the recurrence rule and 223 also reached 11 votes somewhere in the count-matched diagnostic. The [comparison table](outputs/recurrence.tsv) tests the stricter question of whether a single window recurs across both fits and both sampling methods.

The [automatic rule](../../03_adaptive_kinship/BACKGROUND.md) also requires the wider screen and a top 5% rank against at least 19 comparable pairs from disjoint inferred families. It selected 67 recorded and 30 unlisted pairs. Of 231 recurring pairs, 129 lacked 19 comparison pairs. Family scarcity limits what the rank can tell us. A high rank among these comparisons gives no experiment-wide false positive probability.

### Recovery limits

The [127 controls](outputs/controls.tsv) combine 34 archive pairs and 93 from Table S1 of the Colombian paper, including family entries missing from the package metadata. One California comparison, I2710–I2712, had unstable predictions. Of the 126 measured controls, 15 failed the joint test and six more fell short on recurrence. The segment test recovered 17 of 18 first-degree labels. Twenty-six of the 27 additional recoveries beyond the ordinary screen came from Colombia and one from California.

Only two of six recorded pairs across locality labels recurred. In Argentina, I12738–I12742 at 116 km and I14560–I14567 at 4 km recurred, while I12716–I14566 at 13 km passed the ordinary screen but failed the joint test. Each of the three has a date based on a relative. The two recorded Colombian pairs across labels are less than 6 km apart and neither recurred. In Peru, CO001–CO154 had eight votes with a 513-year gap between reported ranges. We kept that pair as a chronological diagnostic. The [Mexican study](https://doi.org/10.1038/s41586-024-07509-7) names twins and relatives by skeletal identifiers. The archive's 0.5-degree entry YCH009–YCH017 did not recur, and the retained YCH017 record has skeletal code YCH041. The control count measures recovery of the specified records, including unresolved entries.

Dates matter even when recurrence and ranks agree. Among pairs with a gap over 100 years, 21 recurred, including two recorded pairs. Five of the 21 also passed the automatic rule. Of 7,704 scored pairs with overlapping direct dates, 32 recurred, including ten recorded pairs. The [summary](outputs/summary.tsv) separates direct and other overlaps, short gaps and long gaps. The 100-year boundary organizes review. It cannot determine a relationship.

## What changed when the background was local?

We refitted seven narrower groups, adding 15,404 direct pair measurements. The pair counts overlap the pooled analysis. Central dates select the first five groups. The two contact-period groups follow the [original inventory rules](../DESIGN.md#sampling-and-chronology).

| Group | People | Scored / possible | Recorded pairs recovered / listed | Unlisted recurring | Unlisted automatically selected |
|---|---:|---:|---:|---:|---:|
| Argentina, 1000–1491 CE | 87 | 3,368 / 3,741 | 5 / 6 | 4 | 0 |
| Mexico, 600–1199 CE | 74 | 2,380 / 2,701 | 3 / 4 | 2 | 0 |
| Peru and Bolivia, 1000–1491 CE | 45 | 957 / 990 | 1 / 1 | 1 | 0 |
| California, 1000–1491 CE | 34 | 548 / 561 | 2 / 2 | 13 | 0 |
| Colombian series from Sirak and colleagues, 1000–1491 CE | 121 | 7,241 / 7,260 | 43 / 55 | 10 | 3 |
| Santiago del Estero, 1492–1700 CE | 42 | 832 / 861 | 3 / 4 | 0 | 0 |
| Early colonial Mexico | 13 | 78 / 78 | No controls | 0 | 0 |

Among pooled signals represented in these refits, **57 of 60 recorded pairs and 26 of 52 unlisted pairs** retained a common 12 cM window. All 57 recorded pairs and 24 of those 26 unlisted pairs also shared a qualifying window across both sampling methods in both fits. Four additional unlisted pairs recurred only in the local analyses. The remaining 119 pooled signals had no applicable refit. Each local group is a subset of the pooled group and reuses the same genotypes. The marker mask, allele frequencies, comparison families and fitted background all change together.

### Tibanica

The three unlisted pairs that met the automatic rule twice connect four people buried at Tibanica. Each pair exceeded every matched reference on retained length in both runs. All three missed the ordinary genome-wide screen twice.

| Pair | Pooled votes, standard / count-matched | Regional votes, standard / count-matched | Comparison pairs, pooled / regional | One window recurring in all four tests |
|---|---:|---:|---:|---|
| I23739–I23746 | 17 / 20 | 17 / 17 | 44 / 27 | Chromosome 2, 157.53–169.53 cM |
| I23746–I23745 | 19 / 20 | 19 / 20 | 43 / 27 | Chromosome 5, 3.01–15.01 cM |
| I23745–I24397 | 14 / 20 | 14 / 12 | 42 / 27 | Chromosome 1, 109.08–121.08 cM |

Votes give each test's maximum out of 20 draws. The last column gives the earliest window meeting the majority rule in all four tests for that pair. The stretches lie on different chromosomes. They cannot establish transmission of a single shared stretch through the group.

[Sirak and colleagues](https://doi.org/10.1016/j.cell.2026.10.010), Data S1 section 5 and Data S2 Table S1, link both I23739 and I24397 to **I22701**. Neither recorded connection recurred in either fit. The three pairs above are absent from those family lists. Table S27 assigns the four individuals distinct library and skeletal records. I23745 and I23746 have contextual dates of 1000–1600 CE. The dates of I23739 and I24397 depend on relatives. The pattern warrants read-level checks before pedigree or network inference. This review does not establish novelty.

### Comparisons across at least 10 km

Of 109,003 pooled comparisons at least 10 km apart with overlapping ranges or gaps up to 100 years, 12 recurred. One was the recorded Argentine pair I12738–I12742. Of the 11 unlisted pairs, only four had overlapping direct dates. None of the 12 had the 19 matched comparison pairs required for a top 5% rank. Among 182,379 comparisons with larger date gaps at these distances, none recurred.

| Unlisted pair | Distance from recorded coordinates | Pooled votes, standard / count-matched | Local votes, standard / count-matched | Date evidence |
|---|---:|---:|---:|---|
| I12354–I12357, Tierra del Fuego | 183.8 km | 19 / 20 | Outside group | Direct overlap, both need marine correction |
| I0751–SN-13, California | 100.7 km | 13 / 20 | Failed joint test | Direct overlap |
| I0758–SN-11, California | 100.7 km | 14 / 20 | Outside group | 13-year gap |
| I0758–SN-53, California | 100.7 km | 16 / 17 | Failed joint test | Other overlap |
| I0750–SC-03, California | 54.3 km | 20 / 20 | Outside group | Other overlap |
| I0751–SC-01, California | 54.3 km | 18 / 20 | Failed joint test | Other overlap |
| I0760–SC-04, California | 54.3 km | 19 / 20 | 8 / 16 | Direct overlap |
| I12718–I12727, Córdoba | 31.4 km | 17 / 20 | 4 / 16 | Other overlap |
| I2705–SM-02, California | 17.9 km | 20 / 18 | 19 / 6 | Direct overlap |
| I2707–SM-02, California | 17.9 km | 15 / 1 | Failed joint test | Other overlap |
| I23672–I23895, Colombia | 13.7 km | 20 / 20 | Outside group | Contextual overlap in the third millennium BCE |

**I2705–SM-02** links [Santa Rosa Island](https://doi.org/10.1038/s41586-023-06771-5) and [San Miguel Island](https://doi.org/10.1126/science.aar6851). Direct ranges of 1262–1387 CE and 1174–1269 CE overlap in 1262–1269 CE. SM-02 lacks a lab code in the archive. Both records are female with mitochondrial lineage A2. The same chromosome 5 window at 54.23–66.23 cM met the standard majority rule twice. Only four comparable pairs were available in the pooled run and two locally. The local count-matched maximum of six votes makes this a tentative lead.

The [Tierra del Fuego pair](https://doi.org/10.1038/s41467-020-17656-w) joins Río Grande and Caleta Falsa. Both records have mitochondrial lineage D1g+16189. There were no matched comparison pairs. The Colombian pair joins Aguazuque and Vista Hermosa. It was the only one of the 11 to pass the ordinary screen and had just three matched comparisons. The [Córdoba supplement](https://doi.org/10.1038/s41586-025-09731-3), Supplementary Data 1, lists no detected relatives for either I12718 or I12727. Dates, labels and coordinates alone cannot establish a link between communities.

Two additional distant signals appeared only in narrower tests. California's I0755–SC-07 spans 54 km and has contextual dates. Argentina's I12359–I12365 spans 179 km with a 120-year date gap. Both obtained 20 votes by each method locally with only two comparison pairs apiece. We keep the latter outside the near-date review.

### Why the largest apparent sharing requires an assay check

The Peruvian pair UC12_25–UC8_8173 showed 3,396.2 cM of coincident intervals in the pooled run. The [source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7414190/) found no first- or second-degree relatives among its six people. We therefore compared the alternative archive records after scoring, keeping them outside learning and selection. In the [assay comparison](outputs/chincha.tsv), all four combinations used the same 426,480 autosomal sites with single-allele calls in all four records.

| UC12_25 record | UC8_8173 record | Mismatch fraction |
|---|---|---:|
| UC12_25_alt.SG (primary) | UC8_8173.SG (primary) | 13.59% |
| UC12_25_alt.SG | UC8_8173_alt.SG | 12.76% |
| UC12_25.SG | UC8_8173.SG | 11.18% |
| UC12_25.SG | UC8_8173_alt.SG | 17.97% |

The two records under each person's identifier also disagree more often than the paired records of three other individuals in that study. One alternate, UC12_25.SG, has a questionable assessment. A difference between records may reflect calling procedures, sample identity or data quality. The primary records passed the automated identity guard, yet changing the representation materially changes the evidence. We retain the original score for audit and withhold a kinship interpretation pending a source-level explanation.

## Reproduction and records

Run `python3 -B verify.py` in this directory for the standard-library check. It reconstructs the pair counts and verifies the retained windows, panel comparisons, family exclusions, ranks and assay comparisons. It uses the deposited summaries of the genetic measurements. The full calculation needs the public genotypes.

* The [manifest](outputs/inputs.tsv) identifies and hashes the four [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) files, three downloads below and the parent study's [people](../outputs/people.tsv) and [relationship](../outputs/relations.tsv) tables. The latter two names refer to the parent inventory at revision `0579bee`. The [sweep roster](outputs/people.tsv) adds the source fields and panel memberships used here.
* [Marker alignment](outputs/alignment.tsv), [orientation](outputs/orientation.tsv), [panel hashes](outputs/panels.tsv), [setup](outputs/setup.tsv) and [validation](outputs/validation.tsv) record harmonization, marker counts, measurements and held-out prediction errors. The archive marker map supplies genetic distances for both collections. We used the unchanged toolkit from `0579bee` with the version-checked Stage 2 engine from `b33aee7`.
* In the [pair ledger](outputs/status.tsv), each character in `later` describes the next person in roster order within that panel, starting immediately after `a`. Codes `t`, `w` and `s` mean ordinary screen, wider only and scored below both. Codes `l`, `d`, `p`, `i` and `u` mean insufficient markers, damage, insufficient peers, iteration limit and unstable predictions. Every scored pair received the direct test.
* The [evidence table](outputs/evidence.tsv) includes every control, ordinary trigger, joint positive and identity warning. Only joint positives receive marker draws. A zero after a failed joint test means no qualifying window. The [chromosome ratios](outputs/profiles.tsv) cover the 22 autosomes for joint positives and identity warnings. The [window starts](outputs/starts.tsv) store half-open ranges of possible 12 cM window starts on a 0.01 cM grid. The [summary](outputs/summary.tsv) groups the same pairs in several ways. Add counts only within a single grouping and panel.
* [Inferred families](outputs/families.tsv) and [reference pairs](outputs/references.tsv) allow recalculation of the rank. Reference entries contain two IDs and the sum of retained hundredths of a cM over 20 draws. Divide by 2,000 for mean retained cM per draw. The rank equals one plus the number of reference pairs meeting or exceeding the target, divided by one plus the reference count. We withhold the rank below six references. The 50,000-pair cap applies only to the background sample.

For a full replay, work in a fresh checkout on Linux. Set `AADR` to the directory of the four public files and `PY` to the Python executable. The original calculation used Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1, GCC and G++ 15.2.0, and Zstandard 1.5.7. The downloads are the [Colombian package](https://server.poseidon-adna.org/explorer/community-archive/2026_Sirak_Colombia/1.0.0) and the two papers' supplements. The configuration below uses 15 workers and one numerical library thread per worker.

```sh
mkdir -p work
curl --fail --location --continue-at - -o work/colombia.zip 'https://server.poseidon-adna.org/zip_file/2026_Sirak_Colombia?package_version=1.0.0&archive=community-archive'
curl --fail --location --continue-at - -o work/sirak.zip 'https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/Supplemental_2026_Sirak_Cell_Colombia.zip'
curl --fail --location --continue-at - -o work/maravall.zip 'https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2025%20Maravall%20Suppl.zip'
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
nice -n 15 "$PY" -B assemble.py "$AADR"
nice -n 15 "$PY" -Bu scan.py --snp "$AADR/v66.p1_2M_compatibility.aadr.patch.PUB.snp" --workers 15
nice -n 15 "$PY" -B tabulate.py
nice -n 15 "$PY" -B chincha.py "$AADR"
nice -n 15 "$PY" -B verify.py --source "$AADR"
```

The pooled scan took 478 seconds and the seven regional scans took another 51 seconds on GEEKOM. These timings exclude preparation, export and verification. Collecting every majority-supported window start from the saved checkpoints took 80 seconds. The eight measurement files retained their original digests. A second export reproduced the compact analytical tables byte for byte.
