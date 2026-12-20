# Reproducing the Abaco comparison

The [registration](DESIGN.md) distinguishes the fixed chromosome 7 test from the supplementary Eleuthera and lineage comparisons. The [input manifest](outputs/inputs.tsv) records public accessions, byte sizes and SHA-256 digests. Entries for named continental tables refer to the [continental outputs](../continent/outputs/) at revision `b85b59a`. The [nuclear](outputs/runs.tsv) and [mitochondrial](outputs/mt_runs.tsv) lists contain the European Nucleotide Archive submission addresses and MD5 digests. They select the indexed hg19 or RSRS alignments from [PRJEB38555](https://www.ebi.ac.uk/ena/browser/view/PRJEB38555) by sample alias and filename. The archive lists the Hope Town shotgun sequencing separately.

## Check the saved results

Run from this directory. The first command uses the Python standard library. It checks the manifests against the saved sources, relationships between tables, case identities, marker counts, coverage limits, control performance, summary calculations, mitochondrial differences and decision rules. The second uses NumPy to compare the likelihoods with direct enumeration of the possible founder alleles. The third checks the original continental results.

~~~sh
python3 -B verify.py
python3 -B test_model.py
python3 -B ../continent/verify.py
~~~

The offline checks do not require individual genotypes. The repeat calculation from the verified alignments reproduced every analysis table byte for byte. Full reconstruction needs the files below and the read counter. Allele calls and primary alignments remain outside the published tables.

## Rebuild the measurements

Use the [continental preparation](../continent/REPRODUCE.md) through construction of the corrected packed matrices. Supply a directory with the [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) annotation and 2M compatibility marker map as AADR. Point PANELS at the corrected matrix directory containing all.npz, all.tsv, islands.npz and islands.tsv. Place the [Fernandes supplement and workbook](https://doi.org/10.1038/s41586-020-03053-2) in its parent directory under the filenames listed in the manifest. The analysis checks both digests. The paper's Supplementary Information, Table S5 and Supplementary Data 1–3, 9, 12 and 13 provide the archaeological, laboratory and family context. The original comparison tables already extracted the published links.

Run with Python 3.11 or newer, NumPy, pysam and a C++17 compiler. The recorded calculation used Python 3.13, NumPy 2.5.5 and pysam 0.24.1. The [existing counter](../../02_pacific/adaptive/epi_counts.cpp) links to the HTSlib supplied by pysam. The fetch stages require 3,261,329,953 bytes in total and retain resumable chunks. Allow about 7 GB of free disk in addition to the existing public inputs. Only the small analysis tables leave the compute host.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 15 python3 -Bu fetch.py work/nuclear
nice -n 15 python3 -Bu fetch.py --mt work/mt
nice -n 15 python3 -Bu reads.py "$AADR" "$PANELS" work/results work/nuclear
nice -n 15 python3 -Bu lineages.py "$AADR" work/mt work/results
python3 -B summarize.py work/results work/rebuilt
for table in work/rebuilt/*.tsv; do
    cmp "$table" "outputs/$(basename "$table")" || exit 1
done
~~~

The analysis recreates both masks from the packed data before excluding nonunique positions. It reproduces six original overlap counts on each marker set. The nuclear counter verifies the index and sample labels, then compares streamed counts with indexed Python recounts on five intervals per person. The mitochondrial analysis checks half-sample calls and recounts each observed Abaco difference by position. The sample field in the header for the Garden Cave individual uses I13736_v39. Supplementary Data 2 and AADR both assign its two libraries S13736 and S14874 to I13736.

## Reading the tables

* [Context](outputs/context.tsv), [assays](outputs/assays.tsv) and [discovery overlaps](outputs/overlap.tsv) identify people, published pair annotations, dates, assays and the markers contributing to the original fits. [Recurrence](outputs/recurrence.tsv) requires the exact start point in both selection methods for a given panel.
* [References](outputs/references.tsv) accounts for all 225 island participants. [Profiles](outputs/profiles.tsv) gives observed and expected archive mismatches by chromosome. Chromosome 0 denotes the sum across all 22. These descriptive ratios use frequencies from the selected representatives. The earlier scan used separately fitted backgrounds. [Controls](outputs/controls.tsv) checks both recorded relatives against the other groups.
* [Quality](outputs/quality.tsv), [identity](outputs/identity.tsv) and [recounts](outputs/recounts.tsv) describe the nuclear assays. [Pair scores](outputs/pair_scores.tsv) gives natural log likelihood ratios and scores per 100 markers. The rows labelled unused contain sites with no joint observation for that pair in either earlier panel. [Trio scores](outputs/trio.tsv) compare the six inheritance patterns on identical three-person observations. The [pair](outputs/support.tsv) and [joint](outputs/joint.tsv) decisions apply the prespecified coverage and consistency rules.
* [Matched differences](outputs/matched.tsv) and [local counts](outputs/local_rank.tsv) compare each partner with one alternative at a time. [Eleuthera](outputs/eleuthera.tsv) reports the partner mismatch fraction minus the PC537 fraction. [Within-person variation](outputs/within.tsv) averages the probability that two reads drawn without replacement at a site differ. [Window comparisons](outputs/windows.tsv) counts eligible windows elsewhere at or above (ge) and at or below (le) the target. It uses scores per 100 sites for pair comparisons and proportions for the two diagnostics.
* [Mitochondrial quality](outputs/mt_quality.tsv), [mitochondrial pairs](outputs/mt_pairs.tsv) and [indexed checks](outputs/mt_checks.tsv) distinguish the interior from all jointly called positions. The [Y table](outputs/y_sites.tsv) gives direct coverage for the two recorded paternal markers. In the autosomal tables, tv denotes the transversion subset. In the mitochondrial pair table, tv counts differences of that type.

## Interpreting a score

At each site the read likelihoods for zero, one or two copies of the first allele use first-allele probabilities of 0.01, 0.50 and 0.99. Let the reference frequency of that allele be $p$. With $n$ people contributing $d$ copies after sampling one allele per person in expectation, the analysis uses $p=(d+0.5)/(n+1)$. A heterozygote contributes half a copy. The [design](DESIGN.md) sets separate minimum counts for the island and Bahamas references.

For a person with genotype likelihoods $g_0,g_1,g_2$, define $t_z=(1-p)g_z+pg_{z+1}$ for inherited allele $z$ equal to zero or one. For a pair sharing one copy, average the product of both people's $t_z$ over a common draw of $z$. For the common-copy trio, take the product for all three. In the different-copy model, draw $z$ and $w$ independently and average $t_z(A)g_{z+w}(B)t_w(C)$. Under independence each person has a separate draw. The [implementation](model.py) sums the log ratios to the independent model. Pair scores use every position available for that pair. The three-person table uses only positions covered in all three. The [additional sensitivity check](outputs/omit_quarter.tsv) sums the saved scores for three blocks at a time, leaving each of the four blocks out in turn. It reports the top two explanations and the difference between them.

The model compares a small set of idealized sharing patterns at fixed frequencies. Correlated neighboring markers, reference frequency uncertainty, mixtures of relationships, switches within a window and genotype errors can affect the scores. The calculation does not phase either copy along a chromosome. Frequencies from the Bahamas provide a local sensitivity check with fewer observations, fewer eligible sites and partial overlap with the Caribbean reference.
