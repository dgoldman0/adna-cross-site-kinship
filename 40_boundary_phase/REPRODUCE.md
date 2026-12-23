# Reproducing Study 40

## Offline verification

From `40_boundary_phase/`, run the Python standard-library verifier and the
NumPy numerical unit-test suite:

```sh
python3 -B verify.py
OPENBLAS_NUM_THREADS=1 python3 -B test_model.py
```

`verify.py` validates every tracked file digest in `checksums.sha256`, confirms
that `CALIBRATION.md` matches the frozen digests of `outputs/calibration_params.tsv`
and `outputs/cutoffs.tsv`, checks disjoint calibration/evaluation populations
and provenance records, rebuilds all six empirical and historical summary
tables byte for byte from the tracked per-window tables, checks cross-table
identities across all simulation summaries (including the three algebraic
identifiability regimes and calibration NLL improvements), and verifies the
public-data boundary.

`test_model.py` verifies single-site log-likelihood identity (`< 1e-12`) with
unchanged Study 39 (`39_phased_copy/model.py`), exact `< 1e-10` numerical
agreement between $O(B \cdot S)$ `sumprod`/`viterbi_dp` and explicit
$O(B^2 \cdot S)$ cutpoint-pair enumeration (`enum_combined`) across all four
layouts (`PDS`, `PSS`, `PDDS`, `PPS`), global column-swap invariance, FHMM
forward-backward consistency against brute-force matrix products, recovery of
all five event classes, and the three algebraic identifiability theorems.

## Public inputs

1. **1000 Genomes high-coverage phased panel (`chr20`, GRCh38, PRJEB55077)**
   plus pedigree (`1kGP.3202_samples.pedigree_info.txt`) and Phase 3 population
   labels (`integrated_call_samples_v3.20130502.ALL.panel`), totaling ~656 MB:

```sh
set -eu
mkdir -p work/inputs work/panel work/out
curl -fSL -C - -o work/inputs/chr20.vcf.gz \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr20.filtered.SNV_INDEL_SV_phased_panel.vcf.gz'
curl -fSL -o work/inputs/pedigree.txt \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt'
curl -fSL -o work/inputs/population.tsv \
  'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel'
gzip -t work/inputs/chr20.vcf.gz
```

   The verified `chr20.vcf.gz` file is `687,320,087` bytes with SHA-256
   `9e936fdf434a4aa4ff1d37c0d386a13a43a7211d4f09fb5da811ed6eb5125626`.

2. **Independent medieval Västerhus family (`chr14`, `chr22`):**
   Reuses the public Study 13 / Study 38 Västerhus archives (`anc5_ch14.h5`,
   `anc5_ch22.h5`, `ancient14.npz`, `ancient22.npz`), passed via
   `--vasterhus-panel` and `--vasterhus-h5`. All SHA-256 digests are recorded
   in [outputs/inputs.tsv](outputs/inputs.tsv).

3. **External segment caller (`ancIBD`):**
   Uses `ancIBD` (`hapBLOCK_chrom`) on a temporary HDF5 constructed from the
   prepared `chr20` family genotypes (thinned to ~1240k density with both
   natural and phase-switched copies), triggered when `--haproh-ref` is passed.

4. **Six historical Tàrrega challenges (`GRCh37`):**
   Reuses the exact frozen `39_phased_copy/targets.tsv` and
   `39_phased_copy/runs.tsv` definitions and strictly public inputs passed via
   CLI arguments (`RAW`, `INDEX`, `SNP`, `REFERENCE`, `PREFIX`, `META`),
   matching the provenance hashes verified in Study 39 and recorded in
   [outputs/inputs.tsv](outputs/inputs.tsv).

## Full numerical replay

Executed on Linux (`geekom`, 32-core workstation, Python 3.11, NumPy 2.4.6,
cyvcf2 0.35.1, h5py 3.16.0, ancIBD, Matplotlib 3.10.6):

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
inputs=work/inputs
panel=work/panel
out=work/out

nice -n 15 python3 -B panel.py "$inputs" "$panel"
cp "$panel"/*.tsv "$out/"
nice -n 15 python3 -B trials.py benchmark "$inputs" "$panel" "$out"
nice -n 15 python3 -B trials.py calibrate "$inputs" "$panel" "$out" --workers 16 --reps 60
cmp "$out/calibration_params.tsv" outputs/calibration_params.tsv
cmp "$out/cutoffs.tsv" outputs/cutoffs.tsv
nice -n 15 python3 -B trials.py test "$inputs" "$panel" "$out" --workers 16 --reps 60 --sep-reps 25 --stress-reps 30
nice -n 15 python3 -B empirical.py "$inputs" "$panel" "$out" \
  --vasterhus-panel "$VASTERHUS_PANEL" --vasterhus-h5 "$VASTERHUS_H5" --haproh-ref "$REFERENCE"
nice -n 15 python3 -B challenge.py "$out" "$RAW" "$INDEX" "$SNP" "$REFERENCE" "$PREFIX" "$META" \
  --vasterhus-panel "$VASTERHUS_PANEL" --vasterhus-h5 "$VASTERHUS_H5"
python3 -B report.py "$out"
python3 -B plot.py
```

Observed runtimes on `geekom`: `panel.py` + `benchmark` ~4 min; `calibrate`
(25,440 trials) 8m 17s; `test` (150,000 trials across main, separation,
multi-event, and 11-condition stress suites) 7m 45s; `empirical.py` (1000G
nuclear, 3-generation, half-sibling, 597 controls, Västerhus, and `ancIBD`)
2m 55s; `challenge.py` 8.7s; `report.py` 13s. Peak RAM remained under 5 GiB.

The six large per-trial simulation tables (`calibration.tsv`, `trials.tsv`,
`alleles.tsv`, `separation.tsv`, `multi_event.tsv`, `stress.tsv`, totaling
~82 MB) remain outside Git; their exact byte counts and SHA-256 digests are
recorded in [outputs/raw_digests.tsv](outputs/raw_digests.tsv). All compact
result summaries and every per-window empirical and historical table are
tracked in `outputs/`.

## Table guide

| Table(s) in `outputs/` | Content |
|---|---|
| `inputs`, `sources`, `inventory`, `modern`, `raw_digests` | SHA-256 provenance for all public files and raw simulation dumps; `chr20` marker, window, and pedigree counts; disjoint population split (`TRAIN` vs. `TEST`). |
| `tau_sweep`, `calibration_params`, `cutoffs` | Calibration-only (`JPT`, `TSI`) LD temperature curve, frozen per-layout hyperparameters, and 48 whole-interval discovery cutoffs. |
| `algorithm_timing` | Single-view runtime scaling (`B = 8..160`) comparing explicit `enum` ($O(B^2 S)$) against `sumprod`, `viterbi`, and `fhmm` ($O(B S)$). |
| `decision`, `whole_interval`, `whole_paired` | Pre-registered advancement audit and head-to-head whole-interval recall/FDF comparison against unchanged Study 39 (`phase`, `fixed`, `unordered`). |
| `event_classification`, `confusion`, `population_breakdown`, `scenarios` | 5-class + `unresolved` accuracy, macro-F1, boundary-vs-phase confusion rates, full confusion matrices, held-out population splits (`CDX`, `FIN`, `STU`, `ACB`), and per-scenario counts. |
| `localization_boundary`, `localization_switch`, `separation_summary`, `identifiability_regimes` | Boundary and phase-switch localization (`<= 0.5 cM`, `<= 0.25 cM`, MAE, median, 90% CI coverage/width), interval IoU, ordering accuracy, and stratified separation curves ($\Delta \in [-4, +4]$ cM). |
| `uncertainty_calibration`, `reliability_bins` | Expected Calibration Error (ECE), multiclass Brier score, log-loss, and 10-bin reliability tables comparing LD-calibrated $\hat{\tau}$ against uncalibrated $\tau = 1.0$. |
| `stress_summary`, `multi_event_summary`, `allele_reconstruction` | 11-condition sensitivity sweep (coverage, error, reference mismatch, marker density), double-switch and internal-core FHMM comparison, and bucket-2 withheld-allele readout & hidden-`P0` Brier loss. |
| `families`, `emp_grid*`, `emp_crossovers*`, `emp_controls*`, `emp_transmissions*`, `emp_ancibd*` | Empirical 1000G `chr20` (nuclear, 3-generation, half-sibling, 597 controls), medieval Västerhus (`chr14`, `chr22`), and external `ancIBD` pairwise segment comparisons. |
| `tarrega_pairs`, `tarrega_challenges`, `tarrega_profiles`, `tarrega_summary` | Unresolved historical diagnostics across all six Tàrrega loci, original vs. later spans, three libraries (`merged`, `shotgun`, `capture`), three frequency references (`EUR`, `local`, `pooled`), and fine-grid per-bin posterior profiles. |
