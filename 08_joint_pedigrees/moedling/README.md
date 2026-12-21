# A second three-generation family at Mödling

**The Austrian family reproduced the recorded three-generation structure on both marker sets.** The disagreement seen on Guam persisted in the all-marker comparison even after the two families were restricted to the same DNA positions and the same pattern of available calls. Differences in marker availability alone therefore leave part of the contrast unexplained. These two families cannot isolate the effect of founder history.

[Registered design](DESIGN.md) · [Source comparisons](outputs/source.tsv) · [Network searches](outputs/ranks.tsv) · [Model fits](outputs/fits.tsv) · [Simulations](outputs/recovery.tsv)

## One case outside the Pacific

The [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) identifies MGS055 as the mother of MGS060 and MGS060 as the father of MGS080. All three come from the Mödling-An der Goldenen Stiege cemetery in Austria and share the contextual range 650–800 CE. Both KIN and BREADR in [Wang et al., Table S4](https://doi.org/10.1038/s41586-024-08418-5) agree on two first-degree relationships and second-degree endpoints. KIN classifies both first-degree pairs as parent and child. The archive gives the directions. We selected the [better covered](outputs/selection.tsv) of two eligible Vienna Basin families with this agreement. One strongly documented family tests the method under favorable conditions.

The [375 eligible people](outputs/people.tsv) passed the earlier study's selection procedure. The three specimen fields supply distinct laboratory identifiers but no independent skeletal codes. The [identity checks](outputs/identity.tsv) found no hold among the three relatives or the comparisons needed for the search. The source uses U for one other person's unknown sex. The builder represents that entry as ?. A conservative grouping of all recorded, weak and secondary contacts put 306 people in the same connected group as the trio. A group this large includes indirect contacts. It served only to exclude potential relatives from the frequency reference, which comprised 55 other groups.

## Finding the middle person

We removed the grandmother–granddaughter comparison before building the network. On all markers the search placed the missing pair first among 25 suggestions through the father. In the opposite direction it ranked the father first among 373 possible intermediaries. [Four candidates](outputs/candidates.tsv) had a measured interval on each side. In the Guam test only one candidate had two such links. The Austrian search used the cemetery's recorded archive contacts and measured the 35 relevant comparisons. It tested no new families. The Pacific search also had separately reviewed screen leads, so these candidate counts are specific to their respective networks.

The transversion-only network search lost both parent–child intervals. The [segment measurements](outputs/arm_scans.tsv) show where this happened. At each half-centimorgan step the scanner accumulates evidence, subtracts 0.025 and restarts at an empty bin. Its opening penalty is 10. The best uninterrupted scores reached 9.52 for the grandmother and father and 6.23 for the father and daughter. Both fell short before the minimum segment length could matter. All 25 forward candidates tied. The father tied for twelfth in the reverse search. These results use the original penalties.

## Testing the family structure

The joint calculation compares 70 inheritance models using observations across chromosomes. It can accumulate evidence across positions even when no single continuous stretch passes the segment requirement. Its unrestricted fits used no pedigree directions. The grandmother and granddaughter already favored a second-degree model in the direct comparison. Adding the middle person selected a three-generation structure, with the two possible directions tied. Recorded parental roles distinguish them.

| Family and observations | Joint sites | All-marker winner | Transversion sites | Transversion winner |
|---|---:|---|---:|---|
| Mödling, original | 36,247 | Three generations | 7,136 | Three generations |
| Guam, original | 37,734 | Parent with two full siblings | 7,091 | Three generations |
| Mödling, common positions and calls | 9,748 | Three generations | 1,859 | Three generations |
| Guam, common positions and calls | 9,748 | Parent with two full siblings | 1,859 | Parent with two half siblings |

The matched comparison uses only calls available for the same role in both families. Each chromosome's [mask checksum](outputs/masks.tsv) covers the physical positions, transversion indicator and presence of calls for A, B and C. Only 3,150 of the 9,748 positions have all three calls. The others have two. Local allele frequencies remain separate. The Guam matched transversion result favored half siblings over three generations by just 0.43 natural log likelihood units. A top rank alone gives little assurance here.

For Mödling the three-generation model beat the full-sibling alternative in [all 64 random subsets](outputs/diagnostic.tsv) matched to the transversion count by chromosome. The corresponding [Guam result](../outputs/diagnostic.tsv) was 25 of 64. Omitting any single chromosome preserved the Austrian preference on both marker sets. In contrast, masking all direct endpoint comparisons left five configurations tied in both families. The [assessments](outputs/assessment.tsv) preserve the distinction between role constraints and DNA evidence.

## Simulated reach

The experiment repeated all 832 simulated families on the Mödling observation map with the original model, seeds and marker fractions. Each entry below counts how often the method preferred descent over two separate ancestral lines among 64 trials per history, assuming the arm lengths were known. These are paired comparisons with full marker availability. They do not estimate accuracy in a population search.

| Generations between endpoints | Correct using endpoints | Correct using all three | False preferences using endpoints | False preferences using all three |
|---|---:|---:|---:|---:|
| 2 | 64 | 64 | 0 | 0 |
| 4 | 64 | 64 | 0 | 0 |
| 6 | 54 | 57 | 5 | 5 |
| 8 | 32 | 42 | 15 | 9 |

At eight generations the apparent gain disappeared with 10% of the positions, where the two counts of correct preferences were 29 and 28. With direct endpoint observations masked, the two histories tied in every simulation. The simulated founders use the local allele frequencies and the model's own independence assumptions. The experiment cannot measure a real founder bottleneck. The [trial records](outputs/trials.tsv) preserve both additional alternatives and ties.

## Reproduction

This study uses the original spaced map and its transversion subset.
The [archived trio command](../../03_adaptive_kinship/joint/legacy.py)
preserves the exact bytes recorded under `joint/__main__.py` in the input
ledger. Both measurement and verification resolve that entry to the
archived file. For new calculations use the [current command](../../03_adaptive_kinship/joint/README.md)
with unspaced observations.

Use the completed [Vienna recovery inputs](../../06_kinship_benchmark/recovery/REPRODUCE.md), the public Pacific matrix and the [pinned network builder](outputs/inputs.tsv). Set `RECOVERY` to the original Vienna recovery directory containing `restricted`, `sources` and `coded`, `ARCHIVE` to the folder containing the public annotation and marker map, `PACIFIC` to the Pacific matrix file and `BUILDER` to Genetic Network Discovery at revision `9ee4489de5e950e2a5afd9d0a32fa46d65123c05`. No code-to-identity key or genotype observations are included in these results.

From this directory run the saved audit with Python and NumPy. Adding the builder path regenerates all four rankings and the role constraints.

```sh
python3 -B verify.py
python3 -B verify.py --builder "$BUILDER"
```

The public-data replay also needs a C++17 compiler. The four-worker run with Python 3.13 and NumPy 2.5.5 took 18 seconds and about 424 MiB peak resident memory on GEEKOM. It reproduced all 420 original Guam scores. The repeated run with the added segment diagnostic reproduced every candidate, score and simulation.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python3 -B repeat.py \
  --recovery "$RECOVERY" --archive "$ARCHIVE" --pacific "$PACIFIC" \
  --builder "$BUILDER" --out work/repeat --workers 4
python3 -B verify.py --builder "$BUILDER" --outputs work/repeat
```
