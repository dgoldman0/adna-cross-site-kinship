# Study 8. How much can a third person tell us?

**Both searches found the right middle person. The genetic observations on the two sides alone could not tell us whether descent continued through that person.** Across all 832 simulated trios, once no marker was visible in both endpoints, a line of descent and two separate ancestral lines into the middle person had equal scores. A recorded parental direction can settle a question that those observations leave open.

[Design and diagnostic amendment](DESIGN.md) · [Portable evidence](outputs/evidence.jsonl) · [Search ranks](outputs/ranks.tsv) · [Family assessments](outputs/assessment.tsv) · [Simulation results](outputs/recovery.tsv) · [Reusable command](../03_adaptive_kinship/joint/README.md)

The [Mödling follow-up](moedling/README.md) tested one documented three-generation family in Austria. The joint calculation recovered the structure on both marker sets, even at positions matched exactly to Guam. The transversion segment search missed both parent–child links. The two-sided observations alone still left competing histories tied.

## Two withheld comparisons

Start with the 120 people in the [Mariana Islands panel](../02_pacific/network/README.md). Hide the outer relationship, every segment on that comparison and its prior screen disposition. For each middle person B, list the pairs connected through B. Then supply just the endpoints A and C and rank all 118 possible intermediaries. The study knew these controls in advance and used reference groups informed by family relationships.

| Recorded family | Forward rank of A and C through B | Reverse rank of B | Intermediaries with measured links to both |
|---|---:|---:|---:|
| Guam, grandmother I24576, father I24517, grandson I24596 | 1 of 3 | 1 of 118 | 1 |
| Saipan, sons I24499 and I24503 through their mother I24297 | 1 of 1 | 1 of 118 | 1 |

These easy searches check whether the machinery works. Neither family tested a choice among several equally documented intermediaries. The [forward](outputs/forward.tsv) and [reverse](outputs/reverse.tsv) tables preserve missing measurements and ties. The [supplementary file](outputs/evidence.jsonl) adds birth ranges for 120 people, 110 recorded comparisons and five other leads from the later adaptive scan. Three of the five have genome-wide support alone. The archive and the published table give opposite maternal directions for I24518 and I24531, so their parent–child relationship has no direction here. It belongs to a different family.

## What the pedigree calculation adds

The [70 competing configurations](outputs/feasibility.tsv) include unsampled generations. A and C could be related through B, or A and C could be related to B through B's different parents. On Guam the two undirected parent–child labels allow unrelated, first-degree and second-degree endpoints. Entering the recorded directions leaves the grandmother–grandson configuration. On Saipan, knowing that one mother had two sons still allows full and half brothers.

The [genetic comparison](outputs/fits.tsv) uses three views of the same marker map. The direct view sees A and C only. The masked view gives each site to either A–B or B–C. The joint view sees all available observations, so it can use evidence about A and C even though the archive label and old segment calls stay hidden. All three views fit the same family models. Each study score measures relative fit under stated assumptions. It gives no pedigree probability.

* **Guam.** The 37,734-site joint fit favored a parent with two full siblings, in conflict with the recorded roles. The 7,091 transversion sites favored a three-generation line in either direction. The direct view already favored siblings on the full marker set. The [diagnostic](outputs/diagnostic.tsv) found that omitting any one chromosome preserved both rankings. Of 64 mixed-marker subsets matched to the transversion count on each chromosome, 25 favored the line of descent and 39 favored the sibling model. Marker choice matters here. The cause of the disagreement remains open.
* **Saipan.** Both the 37,725-site joint fit and its 7,058 transversions favored a parent with two full siblings. In both families the masked views tied across five configurations, including the two separate ancestral lines. The [assessment](outputs/assessment.tsv) keeps a DNA disagreement visible even when the recorded roles settle a relationship.

The 24 other Guam family representatives made eight distinct triples before the registered order repeated. The [roster](outputs/trios.tsv) retains the repeats for audit. Eight additional combinations shifted the starting position by one. Among the 16 distinct triples with no recorded recent connections across groups, the unrestricted fit ranked an unrelated history first once on all markers and six times on transversions. The remaining full-marker winners all used at least one four-generation arm. Reused people, unrecorded relationships and population background make these unsuitable as known negatives. They show why a winning model alone should never add an edge.

## How much did B help at greater distances?

The [paired simulations](outputs/trials.tsv) use the Guam family's observed marker availability and synthetic inheritance. Each row below compares two specified explanations with the same known number of steps on either side of B. In one A is an ancestor of B and B of C. In the other, A and C are ancestors of B through separate parents. The entries count how often descent scored higher in 64 trials per explanation, using every retained marker.

| Steps on each side | True descent, A and C only | True descent, all three | Separate lines mistaken for descent, A and C only | Separate lines mistaken for descent, all three |
|---|---:|---:|---:|---:|
| 1 + 1 | 64 | 64 | 0 | 0 |
| 2 + 2 | 63 | 63 | 0 | 0 |
| 3 + 3 | 51 | 53 | 5 | 2 |
| 4 + 4 | 33 | 39 | 9 | 11 |

At eight generations B changed seven missed comparisons in the right direction and one in the wrong direction. Among the separate lines B introduced six errors and corrected four. With only 10% of the markers the joint comparison favored descent in 30 of 64 true descents and 21 of 64 separate lines. These small samples cannot establish a dependable gain. Giving the test the arm lengths and generating data from its own assumptions makes the simulation easier than a real search.

The 832 simulated families cover four arm lengths with 64 draws each for descent, separate lines and unrelated founders, plus 64 draws with one parent and two full siblings. Each draw contributes three nested marker fractions and three observation views. The [recovery table](outputs/recovery.tsv) separates the head-to-head decisions from unique wins against all simulated alternatives at that arm length. When the endpoints never appear at the same marker, either ancestral direction can explain the two arms equally well under the single-allele model. This limit concerns the tested observations. Recorded roles, phased chromosomes and additional relatives can provide different information.

## Reproduction

The [source register](outputs/inputs.tsv) records code and public inputs including the Allen Ancient DNA Resource v66.p1 (doi:10.7910/DVN/FFIDCW). The original [relationship table](../02_pacific/network/outputs/relationships.tsv) reconciles Liu et al. 2022 Table S33 (doi:10.1126/science.abm6536). Use Genetic Network Discovery at revision `9ee4489de5e950e2a5afd9d0a32fa46d65123c05`. From this directory, run the first check with Python and NumPy. The second also rebuilds both network searches from the pinned builder.

```sh
python3 -B verify.py
python3 -B verify.py --builder "$BUILDER"
```

For full replay use Python 3.13, NumPy 2.5.5, and a C++17 compiler on the compute host. Set `MATRIX` to the frozen Pacific archive, `SNP` to its marker map and `BUILDER` to the network checkout. The four-worker replay took 30 seconds and about 304 MiB peak resident memory on the study machine. Raw observations stay on that host.

```sh
python3 -B test_joint.py "$BUILDER"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python3 -B run.py \
  --builder "$BUILDER" --matrix "$MATRIX" --snp "$SNP" --workers 4 --out work/replay
python3 -B verify.py --builder "$BUILDER" --outputs work/replay
```

The initial run and replay produced identical trial records and search ranks. The diagnostic amendment adds background comparisons and tests marker composition. The numerical suite checks the predicted sharing of each pedigree, exact integration of missing calls, chromosome resets against exhaustive state enumeration, reproducibility of gene drops and the masked tie. The calculation leaves all source panels and the Study 7 calibration protocol unchanged.
