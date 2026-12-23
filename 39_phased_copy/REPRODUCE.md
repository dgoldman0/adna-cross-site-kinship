# Reproducing Study 39

## Offline checks

From this directory in the research repository, run the standard-library
verifier with Python 3. It checks the file digests, independently derives
the calibration cutoffs and family labels, checks paired trials,
exclusions, site denominators and all historical variants, and rebuilds
15 summaries from the compact tables. The second command uses NumPy to
test normalization, ordered likelihoods, exact symmetry, agreement with
Study 38, missing observations, both types of change, masking and
secondary sharing.

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B test_model.py
```

The [registration](DESIGN.md) and its eligibility correction precede
calibration. [Frozen cutoffs](CALIBRATION.md) precede testing. The
[three diagnostics](SUPPLEMENT.md) use the same data after primary
scoring. All study code is here except the reusable definitions in
Study 38's `prepare.py`, `simulate.py`, `families.py` and
`likelihood.py`. Their digests are in the [manifest](outputs/inputs.tsv).
No toolkit installation or genome-wide segment caller is required.

## Public inputs

The [International Genome Sample Resource](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
provides the high-coverage project PRJEB55077 and its pedigree. Phase 3
provides the population labels. The three files total about 427 MB.
The chromosome file contains a CM field on GRCh38. The commands below
use a fresh study work directory.

```sh
set -eu
mkdir -p work/inputs work/panel work/out
curl -fSL -o work/inputs/chr21.vcf.gz \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr21.filtered.SNV_INDEL_SV_phased_panel.vcf.gz'
curl -fSL -o work/inputs/pedigree.txt \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt'
curl -fSL -o work/inputs/population.tsv \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel'
gzip -t work/inputs/chr21.vcf.gz
```

The first transfer had the expected byte count but failed its gzip
checksum. At zero-based offset 133,683,447 the response contained a
200-byte connection error. A second request for bytes 133,660,000
through 133,760,000 inclusive differed only at those 200 bytes. A
third request for bytes 133,681,640 through 133,685,873 reproduced
that part of the second response exactly. The corrected copy passed
the full gzip test. Preparation requires the corrected SHA-256 digest
`a925c112a1085faf01332bef0707b7f0304079fbd974a82de402d248037ea48b`.
The manifest records the actual bytes analyzed. The digest is a local
measurement, independent of the file's internal checksums.

The historical analysis uses different samples and coordinates on
GRCh37. Keep these inputs separate from the chromosome 21 panel.
The [target list](targets.tsv) records inclusive intervals, exact IDs
and their order. The chromosome 2 primary interval is the existing
four-person overlap. The chromosome 1 intervals are the three prior
participant-specific choices. The chromosome 3 and 7 primary intervals
use the initial design spans before the subsequent scoring and
interior choices. These selected
[public candidates](https://github.com/dgoldman0/jewish-genetics/tree/8b82c7fc4f4dcd9f03cf421007960eed346e8968/tarrega_diaspora_haplotypes)
supply questions only. No previous caller, verdict, breakpoint estimate
or likelihood enters the calculations.

| Variable | Required public input or derivative |
|---|---|
| `RAW` | Archived `roquetes_11_called.npz` for [PRJEB107193](https://www.ebi.ac.uk/ena/browser/view/PRJEB107193). The [run list](runs.tsv) identifies the four relevant individuals and eight public shotgun and capture libraries from the [Tàrrega study](https://doi.org/10.3390/genes17030358). |
| `INDEX` | NumPy archive giving the matching 1,145,078-marker GRCh37 index. Only the public chromosome, base position, European frequency and transversion vectors are read. The four digests refer to C-order uncompressed bytes of `chrom`, `bp37`, `af_eur` and `is_tv`, respectively. |
| `SNP` | [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) public file `v66.p1_2M_compatibility.aadr.patch.PUB.snp`. |
| `REFERENCE` | The `all1240` folder from the [hapROH Phase 3 archive](https://zenodo.org/records/4992532), containing chromosomes 1, 2, 3 and 7 plus `meta_df_all.csv`. |
| `PREFIX`, `META` | PLINK file prefix without the extension for the [Behar et al. panel](https://pubmed.ncbi.nlm.nih.gov/25079123/) and Tartu release, plus the public identifier crosswalk `khazar3_public_samples.tsv`. |

The large derivatives are outside version control. Full historical
replay requires the archived calls and index. This study starts from
those calls and does not regenerate them from sequencing reads. It
checks the four public identities, unique library entries, distinct
profiles in each library selection, genotype and array orientation,
strand ambiguity and duplicate marker positions. It relies on the
published sample identities for these previously selected people.
The ROQ2 and ROQ13 comparisons share a related pair. No merged
observation is an independent replication of its component libraries.

Single alleles in the Tàrrega matrix are 2 for the reference allele,
0 for the alternative and 3 for missing. Require unique marker mappings,
agreement on the allele pair and substitution class, and correlation
above 0.97 between archived European frequency and phased reference
allele frequency across the chromosome's target region. Behar allele
counts are aligned to the phased reference, omitting strand-ambiguous
sites. Use both observed copies of the target in their recorded order.
For frequencies use the five European Phase 3 groups, all groups, or
the target's own labeled population, always excluding the target. The
last choice is a sensitivity analysis. It cannot supply an individual's
local ancestry. Direct comparisons count all aligned observed positions
for the pair. Joint comparisons require observations from everyone
before thinning, so the denominators differ.

## Numerical replay

The analysis ran under Linux with Python 3.11.18, NumPy 2.4.6, cyvcf2
0.35.1 and h5py 3.16.0. The simulation uses the fork process model.
Set the historical variables above before running the challenge command.
The modern and family tests can run independently of those inputs.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
inputs=work/inputs
panel=work/panel
out=work/out
nice -n 15 python3 -B panel.py "$inputs" "$panel"
cp "$panel"/*.tsv "$out/"
nice -n 15 python3 -B trials.py train "$inputs" "$panel" "$out" --workers 6
cmp "$out/cutoffs.tsv" outputs/cutoffs.tsv
nice -n 15 python3 -B trials.py test "$inputs" "$panel" "$out" --workers 6
nice -n 15 python3 -B empirical.py "$inputs" "$panel" "$out"
nice -n 15 python3 -B challenge.py "$out" "$RAW" "$INDEX" "$SNP" "$REFERENCE" "$PREFIX" "$META"
nice -n 15 python3 -B supplement.py "$inputs" "$panel" "$out"
python3 -B report.py "$out"
for file in outputs/*.tsv
do
    cmp "$file" "$out/${file##*/}"
done
```

A fresh run from the verified chromosome file reproduced the prepared
panel and 16 source and scoring tables byte for byte. Rebuilding the
15 summaries gave identical files for all 31 tables.

Preparation took about 71 seconds and peaked at 2 GiB resident memory.
Using six workers, calibration took 1.8 seconds and testing 6.5 seconds.
The family and historical checks took 8.2 and 3.9 seconds. The
supplement took 13.7 seconds. These times exclude transfer and prior
processing of the published data. Rebuild the figure from the tracked
tables with `python3 -B plot.py` using Matplotlib 3.10.6. The image digest
can depend on fonts and library versions.

## Table guide

P is a phased participant, D an unordered diploid and S a single
observed allele. In an assignment such as `AB/AC/AD/EF`, A is shared
by the first three participants and the fourth is independent. Letters
identify latent chromosome copies within a fit. They do not identify
parents. Margins are in natural log units relative to the best
competitor, with no conversion to odds of historical ancestry.

| Tables in `outputs/` | Content |
|---|---|
| `inputs`, `sources`, `inventory`, `modern` | Full and modern-only digests, eligibility counts and marker and pedigree totals. The field `unrelated` counts eligible people outside the recorded pedigrees. Cryptic relatedness is possible. |
| `calibration`, `cutoffs`, `trials` | Simulation margins. The key includes population, length, layout, case, replicate and condition. Perturbations reuse founders and observation draws. |
| `performance`, `decision`, `populations`, `scenarios`, `zero` | Recovery, false discovery fractions, paired differences, individual population and scenario results and the supplementary comparison at zero. The figure uses Wilson intervals for proportions and normal intervals for paired differences, conditional on the finite donor pools. |
| `alleles`, `recovery`, `recovery_detail` | Per-trial site counts, correct choices and loss sums, then site-weighted averages pooled and by population. |
| `families`, `siblings`, `controls` | Two-child family identifiers, transmission labels and parental controls. The controls use one child per parental pair. Summing the 5 cM labels only once across layouts and conditions gives three inconsistent transmissions at labeling sites and six at prediction sites. |
| `family_detection`, `family_detail`, `paired_family`, `parent_controls` | Counts of calls by transmission status, family, joint method outcome and control role. |
| `transmissions`, `transmission`, `transmission_detail` | Held-out family site sums and pooled and family-specific results. Only the first child contributes when the parent's genotype is hidden, so the three contributor summaries coincide. |
| `libraries`, `direct`, `challenges`, `sensitivity` | Direct comparison with the final participant, direct counts for every burial, individual fits and the joint summary. Columns `exclude0` through `exclude3` use zero-based order from the target list. Each margin compares a full common fit with that person independent while all others share. |
| `masked`, `hidden` | Supplementary ordinary-condition loss sums by family or population, then site-weighted averages. The mixture integrates two known candidate histories with equal starting weight, updating on unordered detection sites and the prediction marker. |

A phase fit may exchange order. A fixed fit assumes constant order on
the common copy. The unordered control averages the two orientations
at each site. The decision requires the weaker of the two class margins
to exceed the cutoff. Class fits may choose different assignments.
Pooled fits choose the side used to read a withheld allele. `side` is
zero or one for the first or second column, and −1 for two common
copies. `cut` is the change of phase in eighths, zero when absent.
`alt` describes the strongest noncommon competitor, whether or not it
wins. Left or right denotes the portion with sharing. `altcut` is
its breakpoint in eighths. A tied maximum uses the first representative.
For historical rows `noncommon` names the strongest static competitor
even when the split fit is stronger.

`label` includes all positive trials or same-labeled family windows.
`called` keeps the subset passing the phase-aware decision. Prediction
sites are counted only when all required observations are present.
`view=tv` restricts the outcome to transversions. `mask=het` selects
true heterozygotes in the hidden person. `yield90` divides predictions
at or above 90% confidence by the eligible count. `accuracy90` reports
the correct fraction among them. Unavailable quantities are `NA`.
