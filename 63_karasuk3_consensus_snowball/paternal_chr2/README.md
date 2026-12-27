# Which part of chromosome 2 could the mother help test?

**The mother supplied 58 new predictions for the Karasuk-3 brothers.
All 58 fell in the last three centimorgans of the eight-centimorgan
interval.** At the other end, where the three distant burials matched
most strongly, the father's two chromosome copies were almost
indistinguishable. The additional markers did not establish that a
single paternal copy explains all three matches. Both sons fell below
the [registered family control](DESIGN.md), so the comparisons below
are diagnostic.

## Why both sons led to the same people

The [original chromosome 2 search](../outputs/three_horizon_loci.tsv)
paired the father with each son separately. Both searches ranked a man
from Krivyansky-9 first and a woman from Vliněves second among
[more than 10,800 eligible people](../outputs/arm_b_continuous_hits.tsv).
A [separate search of Afanasievo burials](../outputs/arm_a_afanasievo_tracts.tsv)
also picked out the same man at Afanasieva Gora with both sons.

We adapted the [medieval pair analysis in the public Jewish genetics project](https://github.com/dgoldman0/jewish-genetics/tree/99f99ed9a1702e4536d0cf16d663e9ab74acdf06/jewish_levantine_sharing/locus_replay)
to examine the two ends separately. The Karasuk-3 parents and sons have
directly observed diploid genotypes. If the father and both sons carry
A and C, neither father–son pair specifies which allele passed from
father to son. If the mother carries A twice, both boys received C from
their father, assuming accurate genotypes. The original scanner left
all 58 such positions unresolved in both rankings. Nearby markers and
the use of the mother to classify the windows still link this check
to the original selection.

![Counts of informative family markers alongside the three burials' agreement relative to peers across chromosome 2. The first half of the original interval has no new predictions.](figures/paternal_chr2.png)

[Vector figure](figures/paternal_chr2.pdf) · [Family marker counts](outputs/marker_availability.tsv) · [Window comparisons](outputs/contrasts.tsv)

From 96 to 100 centimorgans (cM), the father carried the same allele on
both copies at 1,469 of 1,471 called markers. At one of the other two
sites the mother also carried both alleles. At the remaining site both
sons carried the same allele twice. The brothers gave almost the same
information about the father throughout this half. At positions with
the same inferred paternal allele in both sons, the outside observations
agreed in 1,000 of 1,024 comparisons at Krivyansky-9, 795 of 815 at
Vliněves and 1,182 of 1,229 at Afanasieva Gora. These counts reuse the
discovery data.

From 100 to 104 cM, the father's copies differed at 152 called sites.
The [one-centimorgan counts](outputs/transmission.tsv) place the first
new predictions in the 101–102 cM interval. Across the full 96–104 cM
span the [original grouping rule](../build_loci.py) counted six
differences at 76 sites where the father carried both alleles, the
mother carried one twice and both sons had calls. Two differences
involved a genotype incompatible with the parents. Removing them
leaves four differences in 74 comparisons (5.4%), still above the
5% limit for pooling the brothers. All four fell between 102 and
103 cM. They leave the existence and location of a crossover unresolved.

## What the three burials contributed

Each burial contributes a single observed allele at a called site. Even
someone who carries the predicted copy can contribute an allele from
the other chromosome. We therefore compared agreement against peers
from the same archaeological group, country and assay, within 400 years
of the target's mean date. Each comparison uses the positions called
in both people. The difference is the mean advantage over those peers
in percentage points, with equal weight per peer.

| Burial and sample | Matches / calls at the 58 new sites | Transversions | Usable / selected peers | Peers beaten | Difference |
|---|---:|---:|---:|---:|---:|
| Krivyansky-9, I12687.AG | 8 / 37 | 3 / 7 | 23 / 30 | 4 | −7.5 |
| Vliněves, VLI076.AG | 10 / 28 | 0 / 3 | 3 / 14 | 2 | +4.4 |
| Afanasieva Gora, I3387.SG | 6 / 46 | 1 / 10 | 4 / 4 | 0 | −32.4 |

The rule required higher agreement than at least 80% of usable peers
and a positive mean difference both overall and on transversions,
which are less sensitive to common ancient DNA damage. Krivyansky-9
and Afanasieva Gora fell short. Vliněves had only three observed
transversions, below the minimum of five. Including other assays or
excluding people from the target's site left the classifications
unchanged. The [105 individual peer comparisons](outputs/pairs.tsv)
retain counts even for sparse pairs. Only [18 positions](outputs/joint.tsv) were called in all
three burials, and all three matched the prediction together at one.

The broader comparison uses 2,571 sites where both sons had the same
uniquely inferred paternal allele, including 2,501 sites where both
copies in the father were alike. All three burials exceeded their peers
under the numerical rule in each two-cM interval from 96 to 102 cM.
From 102 to 104 cM only Krivyansky-9 and Vliněves did so, and neither
of the next two intervals met the rule for any of the three. These
changes describe the reach of the original signal at this resolution.
The new markers give no independent endpoint.

The [siblings of two targets](outputs/siblings.tsv) provide context.
At the newly resolved sites, the Krivyansky-9 brother matched 27 of
57 calls and the Afanasieva Gora sister matched 10 of 58. The sister's
untreated library yielded two matches at 12 transversions. Neither
sibling entered the peer comparisons. Across the four positions where
the Karasuk-3 sons differed, the three outside burials supplied only
[five observations in total](outputs/different.tsv), all matching
the second son. Those observations reuse positions and cannot identify
a preferred line of descent.

## How much confidence do the checks allow?

When we hid the father, the [control predictions](outputs/controls.tsv)
matched him at 312 of 327 sites for the first son (95.4%) and 327 of
347 for the second (94.2%) across 92–108 cM. Both fell short of 98%.
The second son also missed the 95% transversion threshold (64/69).
The [diagnostic review after this failure](CONTROL_REVIEW.md) found
300 agreements in 301 positions checkable through both sons. At the
other 33 conflicting positions, one son carried both alleles while
the other and both parents carried the same allele twice. The
[genotype counts](outputs/control_review.tsv) establish the inconsistency
without identifying which person's call was wrong. The better agreement
in the restricted subset cannot remove the original failure.

We also asked how readily the procedure would recover an idealized
match. Each [eligible peer](outputs/recovery.tsv) took the target's
place. In 1,000 draws per assessable peer we replaced each observed
allele with the predicted one with probability one half, preserving
missing positions. The simulation assumes one perfectly matching
copy and random sampling of the two copies.

| Peer group | Assessable / selected | Met the rule before replacement | Met the rule in simulated draws |
|---|---:|---:|---:|
| Yamnaya | 15 / 30 | 0 / 15 | 14,079 / 15,000 |
| Corded Ware | 7 / 14 | 2 / 7 | 5,956 / 7,000 |
| Afanasievo | 4 / 4 | 0 / 4 | 3,794 / 4,000 |

The draws reuse the same people. They omit the initial search among
thousands, possible family call errors and shorter overlaps. They
cannot supply a false-positive rate or justify penalizing an original
nomination. The result leaves all three leads in the study archive
and adds no family or segment record to the network.

## Reproduction

The [input register](outputs/inputs.tsv) records SHA-256 digests for
the public Allen Ancient DNA Resource v66.p1
([doi:10.7910/DVN/FFIDCW](https://doi.org/10.7910/DVN/FFIDCW)),
the original study bundles, the source rosters, the reviewed family
registry and the analysis code. The design uses GRCh37 chromosome 2,
bases 73,193,440–79,859,819 inclusive. The [selected roster](outputs/roster.tsv)
retains assay, site, sample and source information. The
[software record](outputs/versions.tsv) identifies the Python packages.

Run from this directory with Python 3.13. Set `registry` to the
genetic-networks release listed in the input register, `tools` to
the toolkit's `tools/experimental` directory at revision `34c6adaa`,
`archive` to the original study cache and `aadr` to the directory
containing the indexed public genotype archive and marker map. Use
fresh output directories. The first step needs the study checkout
and the registry. The compute steps need the scripts, review note
and selection directory. They use NumPy and the system `zstdcat`.

```sh
python3 -B cohort.py --release "$registry" --toolkit "$tools" --out work/selection
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
nice -n 15 python3 -B extract.py --selection work/selection --toolkit "$tools" \
  --archive "$archive" --aadr "$aadr" --out work/prepared
nice -n 15 python3 -B compare.py --prepared work/prepared --out work/replay
nice -n 15 python3 -B verify.py --prepared work/prepared --out work/replay
```

The [genotype check](outputs/availability.tsv) aligned all 114 selected
archived rows to the public calls. Four additional shotgun records
served as [technical checks](outputs/replicates.tsv) for the diploid
family. The [22-autosome audit](outputs/identity.tsv) compared 114
people and flagged no duplicates. A clean replay on GEEKOM took 12.7
seconds for extraction and identity checks and 0.18 seconds for the
comparison. All 16 output tables reproduced byte for byte. A separate
scalar count reproduced the family controls and the 105 comparisons
on common markers.

Keep the prepared genotypes on the compute host. Compare the compact
tables with `diff -qr outputs work/replay`. Locally, `python3 -B verify.py`
checks the saved results and available study inputs offline.
`python3 -B figure.py` rebuilds the figure with Matplotlib.
