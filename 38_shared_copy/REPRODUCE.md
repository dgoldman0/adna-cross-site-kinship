# Reproducing Study 38

Run these commands from the study directory in the research repository.
The first requires only Python 3 and the tracked files, including the
Study 1 roster and two Study 13 records. It verifies the digests, refits
the thresholds from calibration alone, checks paired simulations, family
roles, label counts and masking denominators, and rebuilds all 14 summary
tables in a temporary directory. The second runs eight small numerical
and inheritance checks with NumPy.

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B test_model.py
```

The [study design](DESIGN.md) preceded scoring. The
[settings](CALIBRATION.md) and score thresholds were frozen before
testing the four held-out populations and families. The simple
transmission comparison, complementary coverage and dependence checks
are [post hoc](SUPPLEMENT.md). The study ran independently of the
toolkit. To check agreement at zero error with the existing single-allele
triple likelihoods, point `TOOLKIT` to a checkout of
[Genetic Network Discovery](https://github.com/dgoldman0/genetic-network-discovery/tree/33aad977915ebfb95ebf8a338fb6ad620f76e8cd).
The comparison checks the source digest before scoring 9 assignments,
8 observation patterns and 99 frequencies. The maximum absolute
difference in 7,128 log likelihood ratios was 1.78 × 10⁻¹⁵.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check_toolkit.py "$TOOLKIT"
```

## Public data and archived derivatives

The [manifest](outputs/inputs.tsv) gives file sizes and SHA-256 digests.
The [1000 Genomes Project high-coverage collection](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
provides the phased chromosome 22 panel on GRCh38 and the pedigree
(PRJEB55077). The population labels come from Phase 3. These commands
retrieve about 446 MB. The map comes from the chromosome file's CM
field. No separate linkage map is required.

```sh
set -eu
mkdir -p work/inputs
curl --fail --location --output work/inputs/chr22.vcf.gz \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz'
curl --fail --location --output work/inputs/pedigree.txt \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt'
curl --fail --location --output work/inputs/population.tsv \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel'
```

For the [Västerhus family](https://doi.org/10.1126/sciadv.aeb8588),
the daughter, mother, father and son correspond to ERR10643317,
ERR16680370, ERR16680394 and ERR16680404. The unrelated ERR4059487
shares the input file and is excluded from the analysis. See the
[identity review](../13_parental_transmission/REPRODUCE.md) and the
[Study 1 archives](../01_viking_age_pilot/README.md). This replay
requires the original derived files, which are outside Git. A fresh
imputation would be a separate analysis. No new alignments or imputed
genomes are needed when the archives are available.

Set `ARCHIVE` to the root containing these files and `MARKERS` to the
public [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW) marker file
`v66.p1_2M_compatibility.aadr.patch.PUB.snp`. The four final manifest
entries record the upstream AADR inputs used in Study 1. Preparation
reads the archived subset and the marker file directly.

```text
01_viking_age_pilot/outputs/viking_roster.tsv
01_viking_age_pilot/work/viking_aadr_2m.npz
01_viking_age_pilot/work/stage3_kindred1/ancibd_h5/anc5_ch14.h5
01_viking_age_pilot/work/stage3_kindred1/ancibd_h5/anc5_ch22.h5
```

The modern panel retained 102,235 unique biallelic positions with
complete calls, after removing all repetitions among 102,467 eligible
records. The panel allele frequency filter includes all participants.
Nonpedigree references supply the frequencies used by the modern
likelihoods. For simulations, the first 40 eligible people in each
population supply the frequency estimate and the other 59–67 supply
intact founder copies. Calibration used JPT and TSI. Testing used CHB,
FIN, GIH and LWK. Empirical families use the broader population group
or a pooled reference. The same people do not supply simulated founder
copies and family observations. Both analyses draw on the same panel
and its marker ascertainment.

The ancient files use their own genetic map, allele frequency field
and aligned coordinates. The archived daughter contributed 16,577
direct observations at 30,296 eligible markers on chromosome 14 and
6,781 at 13,103 on chromosome 22. At confident imputed homozygotes
her single allele agreed 11,474/11,500 and 4,527/4,532 times,
respectively. This checks allele orientation. Imputed family calls can
remain correlated with the daughter's observations. At 5 cM the
reserved labeling markers excluded 16 inconsistent transmissions in
the modern sample and two in the ancient sample. The disjoint set
of prediction markers had 19 and one, respectively, across parental
directions. The counts refer to transmissions in windows.

## Full numerical replay

The analysis used Linux, Python 3.11.18, NumPy 2.4.6, cyvcf2 0.35.1
and h5py 3.16.0. The parallel simulation uses the Linux fork context.
The complete rerun from the public files reproduced the three prepared
array archives and all 14 numerical input and result tables byte for byte.
On the study machine, preparation took 77 seconds with about 2 GiB
peak resident memory. Six workers took 3 seconds to calibrate and
7 seconds to score the paired tests. The families took 8 seconds and
the three supplements together took about 13 seconds. These timings
exclude transfers and generation of the original archived files.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
in=work/inputs
panel=work/panel
out=work/replay
mkdir -p "$panel" "$out"
nice -n 15 python3 -B prepare.py "$in" "$panel" --archive "$ARCHIVE" --snp "$MARKERS"
cp "$panel/inputs.tsv" "$out/"
cmp outputs/inputs.tsv "$out/inputs.tsv"
nice -n 15 python3 -B simulate.py calibrate "$in" "$panel" "$out" --workers 6
cmp outputs/thresholds.tsv "$out/thresholds.tsv"
nice -n 15 python3 -B simulate.py test "$in" "$panel" "$out" --workers 6
for job in families simple complement histories
do
    nice -n 15 python3 -B "$job.py" "$in" "$panel" "$out"
done
python3 -B summarize.py "$out"
for table in outputs/*.tsv
do
    cmp "$table" "$out/${table##*/}"
done
```

To regenerate the plot from the tracked performance table run
`python3 -B plot.py` with Matplotlib 3.10.6. Image hashes can depend
on fonts and rendering libraries.

## Reading the tables

All files below are tab-separated files in `outputs/`. The study uses
the seed 38038. Trial keys include population, length, group size,
inheritance case, replicate and condition. The paired conditions reuse
founders, observation draws and error uniforms. Lengths are analyzed
separately. Genetic linkage can correlate results even when the
position sets are disjoint.

| Files | Interpretation |
|---|---|
| `inputs`, `pools`, `calibration`, `thresholds` | Source digests, population counts, calibration rows and frozen rules. A score must strictly exceed the cutoff. |
| `simulation`, `performance`, `populations`, `decision`, `scenarios` | Per-window margins, pooled and population outcomes, the decision by condition and the breakdown by imposed history. An abstaining method makes zero calls. Its false fraction is undefined. A numerical gain over zero calls does not compare two calibrated operating points. |
| `families`, `orientation`, `siblings`, `controls` | Public identities of two-child families, allele agreement, sibling transmission labels and one-child parental controls. |
| `family_detection`, `family_detail`, `parent_controls` | Calls, eligible windows, stability under quarter omission, and raw positive margins for the full and restricted models. |
| `prediction`, `sim_loss`, `sim_loss_detail` | Per-trial loss sums and site-weighted averages per simulation condition and population. |
| `family_loss`, `transmission`, `transmission_detail` | Corresponding checks against the withheld second child's transmission. |
| `simple`, `simple_comparison` | Empirical probability and hard-call comparisons, including all called windows regardless of label. |
| `coverage`, `complement` | Sums by family or population and pooled results when the first contributor is hidden at prediction markers. |
| `histories`, `mixture` | Sums by family or population and averages for independent secondary copies, two mixtures and the imposed simulation history. |

The scores `mixed`, `single`, `pairwise` and `limited` represent the
mixed observations, repeated single-allele draws, weakest pair and
restricted alternatives. `NA` denotes unavailable scores or undefined
ratios. `ts_fit` and `tv_fit` record the best fit within transitions
and transversions. For an alternative without a common copy, letters
name copies and slashes separate people. A code such as `left2`
denotes a common left part ending after quarter two. The code records
one maximizer when alternatives tie. A tie at the common versus
alternative margin does not pass. `omit` uses only constant models
after leaving out each quarter in turn.

In the prediction summaries `label` includes every positive window,
`passing` its subset passing the interval test, and `het` the sites
where the first observed genotype has different alleles. The
`simple_comparison` table uses `same` for same-copy labels and `hit`
for every call. The masking comparisons use `homo` for checkable
hidden parents and `any` for all simulation truth. A suffix or view
`tv` restricts the evaluation to transversions. `yield90` divides
confident predictions by all eligible site observations. `accuracy90`
divides correct confident predictions by confident predictions.

The dependence check uses equal prior odds. It multiplies the summed
detection log likelihood ratio by 1 or 0.25 and adds the prediction
site's own log likelihood ratio once. The reported mean weight on
extra sharing averages the detection weights over windows before that
last update. For unscorable intervals the detection weight stays at
one half. No public table contains a reconstructed sequence.
