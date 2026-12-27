# From a low mismatch rate to a test of inheritance

A person with two very similar copies of a chromosome interval usually
contributes the same allele whichever copy is sampled. This makes a long
run of homozygosity (ROH) useful for comparing a burial with a living
person. In [the original screen](outputs/module3c_roh_anchored_modern_hits.tsv),
the modern participant had two identical alleles at every site used to
count differences. Either of the participant's chromosome copies would
give exactly the same result there.

The decisive test uses the other sites. Where the modern copies differ,
we can ask how consistently the ancient reads match the **same** copy.
We froze the three intervals and [decision rules](DESIGN.md#phase-2-can-a-single-chromosome-copy-account-for-each-of-the-three-phase-1-matches)
before examining the reads. All measurements here reuse the people selected
in Phase 1. Agreement between methods tests the measurement and its
sensitivity to the choice of reference panel. It cannot independently
establish how unusual the initial selection was.

## Huaqiao and the neighboring cave

Huaqiao NL26 was a woman buried in Guangxi, directly dated to 1437–1625
cal CE. Her reads reproduce a distinctive local pattern. At positions
where the modern copies agreed, three Miao participants had the three
lowest transversion mismatch rates in the left interval among 107 East
Asian comparisons. In the right interval the leading Miao participant
had two differences in 333 comparisons. The next participant, from the
Yi sample, had 14 in 329.

The difficulty comes into focus in the left interval. Consider the copy
of `HGDP01197.DG` that fits best over all 10 centimorgans. From 11.05
to 12.05 Mb that copy differs from the burial at 47 of 48 informative
sites. From 14.05 to 15.05 Mb it matches at all 37. Both phase estimates
give those counts. We can identify stretches of close similarity, but
an error in phasing can also switch the apparent match between copies.
The evidence cannot locate an ancestral crossover between the two
participants' best intervals or identify NL26 as Miao.

The [genome-wide search for shared segments](outputs/p2_overlaps.tsv)
used the original people and a different measure of sharing. The program
ancIBD called 7.12 cM with `HGDP01197.DG` at 10.87–15.54 Mb and 6.96 cM
with `HGDP01196.DG` at 15.70–19.67 Mb. These calls cover 82.8% and 82.5%
of the original physical spans, respectively. Both exceed the prespecified
half-coverage criterion and both fall below the 8 cM priority threshold.

An [additional check at the caller's boundaries](outputs/p2_cores.tsv)
finds zero opposing transversions among 268 and 269 directly compared
modern homozygotes. Each of these model-selected intervals also has zero
opposing high-confidence imputed homozygotes. But at the sites where
the modern copies differ, the better copy still disagrees at 17 or 20
of 45 transversions on the left and 12 or 21 of 44 on the right,
depending on phase. Shorter boundaries alone cannot account for the
disagreement. Inferring an underlying shared segment allows uncertainty
about phase that the fixed-copy test explicitly measures. Both results
are relevant to whether a continuous inherited copy has been resolved.

Across all 22 autosomes six calls reached 8 cM, all in the East Asian
panel. Four involve three other Miao participants, one involves a Han
participant and one a Yi participant. Two Miao calls overlap each other
on chromosome 2. Of the 171 density-qualified calls of at least 4 cM,
55 involve the ten Miao participants and 116 the other 97 East Asian
participants. The ten all have at least one call. This pattern suggests
an affinity extending beyond one exceptional stretch of chromosome 20.
The comparison is descriptive because the panel was chosen after the
initial finding, population histories differ and calls overlap.

Huatuyan NL18 has a 14.66 cM run of homozygosity in much the same place.
His reads differ from the two modern participants at 11 of 133 and 14 of
131 transversions where their copies agree. Across seven neighboring
burials and two comparisons each, seven comparisons had at least 80
homozygous and 20 informative heterozygous transversions. None passed
the two mismatch thresholds. The seven sparser comparisons remain
unresolved. In particular, two zero counts in the left interval rest on
only 23 and 24 sites. These comparisons leave room for sharing of one
copy in a neighbor whose two copies differ.

## Sambaqui do Limão and the Maya comparison

Of the 64 participants from the Americas, the original Maya participant
(`HGDP00868.DG`) was again the closest to EPS001 where both modern copies
agreed. The reads differed at one of 373 transversions. The ranking changed
when we tested the 43 transversions where the copies differed. The closer
copy had four mismatches with reference-assisted phase (first of 64)
and 16 with phase based on the study participants alone (18th of 64).
Both exceed the 5% ceiling. Across all 209 informative variants the
corresponding counts were 42 and 91. The orientation of the two selected
copies disagreed at 99 of those sites.

The genome-wide caller found no segment overlapping 75.16–88.19 Mb on
chromosome 8 in this pair. Its 4.40 cM call at 97.36–101.78 Mb lies
elsewhere. Of 13 high-confidence opposing homozygotes at transversions in
the selected window, only one had direct observations on both sides.
Two more had a usable ancient read but lacked a typed modern observation.
Ten lacked a usable ancient call even after inspecting the reads on the
larger imputation grid. The extra imputed conflicts therefore carry less
weight than the instability of the directly observed comparison.

The broader result is clearer. The scan found 27 qualifying segments of at
least 8 cM with 20 participants from the Americas. Four were Maya, six
Karitiana, two Suruí, three Piapoco, four Pima and one Quechua.
The 27 calls occupy 17 distinct spans. The direct transversion mismatch
rate was lower inside 26 of them than on the rest of the corresponding
chromosome. No participant outside the Americas panel had a call that
long with EPS001. The longest call was 11.20 cM with a Piapoco participant.
The recurrence of some intervals across people and the unequal histories
of population bottlenecks limit any inference of individual relationships.
The Brazilian burial documents genetic affinities across distant parts of
the Americas. It does not establish when the chromosome 8 similarity arose.

## Direct observations

The [nine nuclear samples](phase2_runs.tsv) comprise Huaqiao NL26 and
seven Huatuyan burials from [Wang et al.](https://doi.org/10.1016/j.cell.2021.05.018)
and EPS001 from Sambaqui do Limão in the [Brazilian coastal study](https://doi.org/10.1038/s41559-023-02114-9).
The Guangxi alignment files are publicly accessible through
[GSA-Human HRA000451](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA000451).
We used the sample and run mapping in the deposit and the
[archive checksum list](https://download.cncb.ac.cn/gsa-human/HRA000451/md5sum.txt).
For Brazil we reconstructed aligned reads from the public SRA Normalized
copy of the [nuclear run ERR11769648](https://www.ebi.ac.uk/ena/browser/view/ERR11769648).
The [source table](outputs/p2_sources.tsv) gives byte counts, archive MD5,
local SHA-256, and the reconstructed alignment hash where applicable.

We checked the GRCh37 chromosome 1 length and excluded unmapped, secondary,
supplementary, duplicate and failed-quality reads and mapping qualities
below 30. Masking seven bases at each end addressed untreated libraries and
the observed terminal damage in EPS001. We counted bases with quality at
least 30 at unique public AADR v66.p1 compatibility positions. Each site
contributed at most one vote. Ties and bases outside the recorded allele
pair contributed none. At transversions, which are less susceptible to
terminal deamination, we compared every file with each of the nine archived
profiles. The [identity matrix](outputs/p2_identity.tsv) and
[read checks](outputs/p2_reads.tsv) preserve the denominators.
The chromosome 22 depth in this table averages the chromosome, including
bases outside the capture targets.

Huaqiao's majority allele agrees with her archived single allele at
98.14% of 167,359 transversions across the autosomes. At 2,404 of the
3,111 discordant sites, both alleles are present in the reads. The
[additional check of the ancient calls](outputs/p2_allele_qc.tsv)
found no disagreement at 419 and 427 comparable transversions in the
two overlapping Huaqiao windows, or at 450 in the Brazilian window.
Where exactly two qualifying reads were available, the two agreed at
all 78, 77 and 132 transversions respectively. These observations support
low heterozygosity in the burials at the selected positions. They do
not resolve phase in the modern participants.

The Study 52 depth heuristic compares chromosome X with chromosome 22.
The ratio depends on which sites a capture assay targets. We retain that
diagnostic separately from the published molecular sex. Huaqiao NL26,
Huatuyan NL11 and NL19 had 1,855, 22 and 24 reads on Y against 380,822,
2,190 and 2,895 on X respectively. These counts support the published
female assignments despite the depth heuristic classifying all three
as male. The reconstruction of EPS001 used the
autosomes, X and mitochondrial sequence, so its Y count is unavailable.
All kinship tests use the autosomes alone.

The [modern panel](outputs/p2_modern_panel.tsv) contains 107 East Asian and
64 American participants, 20 more distant comparisons, and one positive
control from the unrelated Phase 1 core. We checked modern sample identifiers
against the reference panel. Both phase estimates used Beagle 5.5 and
excluded ancient genotypes. The [first](outputs/p2_modern_qc.tsv) used the
1000 Genomes Phase 3 reference. The [second](outputs/p2_rephase_qc.tsv)
used the 3,121 modern genomes in the Phase 1 core alone. We retained
directly typed heterozygotes where both phase estimates preserved the
genotype after aligning allele order. Modern homozygotes need no phase
estimate and use all directly comparable sites.

For each phase estimate we selected the chromosome copy with fewer
transversion mismatches in the full interval. The same copy had to do
better across all informative variants. The indices 0 and 1 are arbitrary
within each estimate. The [interval table](outputs/p2_loci.tsv) gives
both counts. The [profiles](outputs/p2_bins.tsv) follow the chosen copy
across bins up to 1 megabase (Mb) wide and 3 Mb of flanking sequence on
each side. Neither flank contributes to copy selection. The
[regional comparisons](outputs/p2_peers.tsv) rank each rate within the
corresponding panel, with equal rates sharing a rank. The
[seven Huatuyan comparisons](outputs/p2_neighbors.tsv) use each original
Miao participant at the corresponding position. Relatives and sparse
profiles have limited value as additional evidence.

The [archived-genotype check](outputs/p2_discovery.tsv) uses the Phase 1
genetic endpoints as printed to two decimal places in centimorgans (cM).
It recovers all three transversion numerators and denominators. In Brazil
the rounded upper limit of 101.71 cM includes two additional transition
mismatches at positions 88,197,022 and 88,203,863, beyond the reported
88.19 Mb endpoint. The rounded coordinates yield 20 differences across
1,800 sites compared with the original 18 across 1,800. The read tests
and comparisons between maps use the published physical endpoints
throughout.

## Genome-wide comparison

We used GLIMPSE2 to infer diploid genotypes from the masked alignments of
the two focal people. [Genotype quality](outputs/p2_imputation.tsv) records
the number of sites on the reference grid, the number called, the proportion
of calls assigned probability at least 0.99 and agreement of high-confidence
homozygotes with the archived transversions. Such agreement is an internal
consistency check because the alignments underlie both estimates.

Of 1,101,064 autosomal sites, 53 were missing in each focal genome.
Among called sites, 87.07% in Huaqiao NL26 and 86.30% in EPS001 reached
probability 0.99. High-confidence homozygotes agreed with 69,287 of
69,311 and 60,922 of 60,932 archived transversions, respectively.
Both passed the two eligibility criteria.

We ran ancIBD on all 22 autosomes for each focal person against every
member of the modern panel. The additional pair from [Study 52](../52_levant_palestinian_mesoscale/README.md)
tests recovery of a known long tract on chromosome 13. The
[scan register](outputs/p2_scan.tsv) includes chromosomes with zero calls.
The [segment table](outputs/p2_segments.tsv) reports calls from 4 cM, with
a flag for at least 220 markers per cM. The [pair totals](outputs/p2_genome_pairs.tsv)
use only calls meeting that density, retaining the longer call where
intervals overlap. Opposing homozygotes require genotype probability at
least 0.99 for both people. Counts outside a segment use the rest of that
chromosome. Raw counts for the Study 52 control are marked `NA` because its
archived genotype checkpoint supplied the control.

The chromosome 13 positive control recovered 24.00 cM from 74.11 to
99.31 Mb, compared with 24.01 cM in Study 52. This checks recovery of
one long segment. Sensitivity at 7–10 cM or in other populations remains
uncertain.

The [regional summary](outputs/p2_regions.tsv) counts people and calls
separately. As a descriptive check on clustering, we merge overlapping
physical intervals of at least 8 cM across people within each row to
count distinct spans. Two calls can overlap on the map and involve
different inherited copies. The column `raw_lower_ge8` counts segments
with a lower direct transversion mismatch rate inside than elsewhere
on that chromosome. This comparison gives context for the model calls.
It has no minimum effect size and does not establish a pedigree.

High average density can conceal [large gaps between consecutive markers](outputs/p2_marker_gaps.tsv).
In particular, the 14.89 cM chromosome 18 call between NL26 and Miao
participant `HGDP01195.DG` spans a 3.43 Mb gap. The marked portions
on either side extend 6.73 and 7.91 cM. We therefore treat the length
of this one call cautiously. As an exploratory sensitivity check, dropping
every call with a step of at least 1 Mb leaves five of six long Guangxi
calls across the same five participants and 19 of 27 Brazilian calls
across 15 participants. None of these sensitivities changes the registered
target intervals or the reported primary counts.

For the [fixed-window comparison](outputs/p2_overlaps.tsv) we measured the
largest physical overlap with a single qualifying call in the same pair.
A 4 cM call can therefore cover half an 8 cM candidate. We also report
calls of at least 8 cM separately. The [diagnostic breakdown](outputs/p2_conflicts.tsv)
was added after observing differences between raw and imputed counts. It
partitions high-confidence comparisons by the availability of direct calls
on the compatibility grid. We also inspected reads at all transversion
conflicts on the imputation grid. An unobserved allele inferred from a
reference panel carries different evidence from an allele read in the
sample.

## Reproduction

Run from this directory with Python 3.11, the recorded
[analysis packages](outputs/p2_versions.tsv), Java, zstd, and the
[reference and executable manifest](outputs/p2_references.tsv).
The [input index](outputs/inputs.tsv) includes the public AADR files and
the manifest hash. Supply these environment variables for the input roots.

| Variable | Contents |
|---|---|
| `AADR` | Read-only v66.p1 annotation, compatibility sample and marker indexes, and compressed TGENO |
| `REF` | `haproh_ref/1000g1240khdf5/all1240`, `refs/1000g_phase3_b37` with maps, chunks and reference binaries, and `refs/hs37d5/hs37d5.fa` with index |
| `TOOLS` | `mamba_bio/bin`, `mamba_sra/bin` and `glimpse2` |
| `BEAGLE` | Path to `beagle.27Feb25.75f.jar` |
| `S52_WORK` | Study 52 Stage 2 directory containing `ancibd_h5` and `checkpoints/I11095.npz` |
| `S70_WORK` | Local working directory, default `work/phase2` |

The following is a serial schedule. The chromosome workers use one BLAS
thread per process. Each sample can resume from its verified archive,
allele counts and imputed checkpoint. Use a separate working directory
when changing input files or settings. Keep the
[compact checkpoints](outputs/p2_checkpoints.tsv) with the source records.

```bash
nice -n 15 python phase2_fetch.py
nice -n 15 python phase2_provenance.py --references
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python phase2_moderns.py --extract --workers 2 --threads 2
nice -n 15 python phase2_rephase.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python phase2_reads.py --workers 7 EPS001
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python phase2_reads.py --workers 5 HuatuyanNL18 HuatuyanNL21 HuatuyanNL02 HuatuyanNL06 HuatuyanNL11 HuatuyanNL17 HuatuyanNL19
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python phase2_reads.py --workers 7 HuaqiaoNL26
nice -n 15 python phase2_loci.py
nice -n 15 python phase2_allele_qc.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 15 python phase2_genome.py --workers 4
nice -n 15 python phase2_genome.py --report
nice -n 15 python phase2_call_diagnostics.py
nice -n 15 python phase2_support.py
nice -n 15 python phase2_provenance.py
python make_phase2_figure.py
python verify.py
```
