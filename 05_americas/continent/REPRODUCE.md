# Reproducing the continental sweep

The [design](DESIGN.md) records the initial comparison at revision `04858f0` and the identity amendment at `ce88c47`. The [earlier sweep](../sweep/README.md) supplies the fixed six-area reference tables and shared functions for preparing assays, running the scanner and verifying results. The [inventory](../README.md) supplies the archive roster and its two Caribbean date groups.

## Check the deposited results

Run these commands in this directory with Python 3.10 or later. Only the standard library and deposited files are needed.

```sh
python3 -B ../verify.py
python3 -B ../sweep/verify.py
python3 -B verify.py
```

The first command checks the parent inventory. The second checks the six-area comparison. The last checks the continental inputs, every pair's disposition, eligibility totals, interval geometry, retained lengths, reference ranks, publication links, previous signals and the offline explorer. It reconstructs the summary tables from the compact results. Computing the underlying genetic measurements requires the public source files.

## Full calculation

Use a fresh checkout on a Linux compute host. Set `PY` to the Python executable and `AADR` to the directory containing the four files from the [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) in [inputs.tsv](outputs/inputs.tsv). These are the 1240K annotations, public 2M compatibility individual index and marker map, and compressed 2M genotype file. Also place the three public ZIP files listed in that manifest in `../sweep/work/` as in the [previous instructions](../sweep/README.md#reproduction-and-records). The last two manifest rows refer to the people and relations tables in `../outputs/`. The earlier study's genotype matrices and checkpoints are unnecessary.

The [Fernandes et al.](https://doi.org/10.1038/s41586-020-03053-2) and [Ferraz et al.](https://doi.org/10.1038/s41559-023-02114-9) supplements support the identity review and the published comparisons. Their identities are in [public_sources.tsv](outputs/public_sources.tsv). The software uses Python with NumPy and SciPy, GCC, G++, Zstandard and Poppler's `pdftotext`. The scanner verifies the [original segment engine](../../01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py) against its expected hash. If the host has a different copy in the earlier pilot directory, pass `--pilot` with a separate, verified copy from revision `b33aee7`.

```sh
mkdir -p work
curl --fail --location --continue-at - -o work/fernandes.pdf 'https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2020_FernandesSirak_Nature_Caribbean_Supplement.pdf'
curl --fail --location --continue-at - -o work/fernandes.xlsx 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-03053-2/MediaObjects/41586_2020_3053_MOESM4_ESM.xlsx'
curl --fail --location --continue-at - -o work/ferraz1_ESM.pdf 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41559-023-02114-9/MediaObjects/41559_2023_2114_MOESM1_ESM.pdf'
curl --fail --location --continue-at - -o work/ferraz3_ESM.xlsx 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41559-023-02114-9/MediaObjects/41559_2023_2114_MOESM3_ESM.xlsx'
curl --fail --location --continue-at - -o work/ferraz11_ESM.xlsx 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41559-023-02114-9/MediaObjects/41559_2023_2114_MOESM11_ESM.xlsx'
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
nice -n 15 "$PY" -Bu run.py "$AADR" --assemble --workers 15
nice -n 15 "$PY" -Bu export.py
nice -n 15 "$PY" -B explorer.py
nice -n 15 "$PY" -B verify.py --source "$AADR"
```

The first Python command assembles 1,226 records, fits the initial genome-wide background and verifies the [identity evidence](outputs/identity.tsv). This audit requires no segment calls. The program then assembles the 1,223-person cohort in `work/unique/`, runs the complete segment test and repeats it in the six narrower groups. To restart from the old audit matrix, replace `--assemble` with `--refit`. To resume after corrected assembly, omit both options. The optional `--panels` argument takes one or more panel names from [cohorts.py](cohorts.py). A replay verifies the digests and pair order of saved 1,000-pair blocks before reusing them. A changed input or sampling schedule gets a different checkpoint directory. The genotype matrices, compiled code and full measurement records stay outside version control.

On GEEKOM the corrected full fit took 1,218 seconds. The four regional fits took 456 seconds and the two Caribbean date groups took 19 seconds. These 1,693 seconds exclude preparation, export and verification. The superseded 1,226-record calculation took a further 1,706 seconds. It ran through the segment tests while the identity review was under way. The replay needs only its genome-wide fit. A separate rebuild reproduced all seven corrected genotype matrices and rosters byte for byte, and a second export from the completed measurements reproduced all 17 exported tables. The full source check also recomputes eligibility and checks for residual mismatch ratios below 0.62.

For each group, the [unchanged scanner](../../03_adaptive_kinship/METHOD.md) fits the genetic background in three chromosome rotations. It withholds pairs with fewer than 3,000 shared markers or 600 transversions, insufficient support, unstable predictions or a damage restriction. Both genome-wide screens are evaluated, and every eligible pair gets the same joint interval test. The 50,000-pair cap applies to the reference sample only. The program repeats the interval calculation in reverse pair order for joint positives and checks that the baseline intervals and standard votes agree before exporting the count-matched diagnostic.

## Interpreting the files

| Files | How to read them |
|---|---|
| [People](outputs/people.tsv), [controls](outputs/controls.tsv) | Each person has a primary assay, roster origin, original date and location fields, flags and group memberships. Controls are unordered pairs deduplicated across assay records and the Colombian supplement. |
| [Identity review](outputs/identity.tsv) | Ratios compare observed mismatches to the initial genetic background. The last column gives one ratio per autosome. Three rows identify repeated samples. The fourth records a combined assay and its single-person replacement. The original combined date remains in the method field for I9054. |
| [Alignment](outputs/alignment.tsv), [orientation](outputs/orientation.tsv), [panel hashes](outputs/panels.tsv), [setup](outputs/setup.tsv), [validation](outputs/validation.tsv) | These identify the genetic inputs, their shared orientation, marker and family counts, full measurement hashes and prediction error on held-out chromosomes. |
| [Status](outputs/status.tsv) | Read each row against the people table filtered to its panel. Each character in `later` describes the next person in order after `a`. Codes `t`, `w` and `s` mean ordinary screen, wider only and scored below both. Codes `l`, `d`, `p`, `i` and `u` mean insufficient markers, damage, insufficient peers, iteration limit and unstable predictions. |
| [Evidence](outputs/evidence.tsv), [profiles](outputs/profiles.tsv) | Includes all controls, earlier recurring pairs, published Caribbean comparisons, ordinary triggers, identity warnings and joint positives. Only joint positives receive marker draws. After a failed joint test, zero votes means there was no qualifying baseline window. Profiles give normalized mismatch by autosome for joint positives and identity warnings. |
| [Starts](outputs/starts.tsv), [pairs](outputs/pairs.tsv) | Each half-open range of start positions on the 0.01 cM grid admits a full 12 cM window supported in at least 11 of 20 draws. A shared window requires the identical start on the same chromosome in each relevant run. The columns ending in `_with_density` require both sampling methods. A value of `none` means no such window and `NA` means the comparison was unavailable. |
| [Families](outputs/families.tsv), [references](outputs/references.tsv) | The reference list gives pairs and retained length in hundredths of a centimorgan summed over 20 draws. Divide by 2,000 for mean cM per draw. Neither focal family can contribute. Each reference family contributes at most one person. The rank is (1 + number matching or exceeding the target) / (1 + number of references). It is withheld below six references. |
| [Published](outputs/published.tsv), [recovery](outputs/recovery.tsv) | Fernandes Table S5 reports family relationships and Supplementary Data 13 reports X chromosome sharing. A supplemental check uses the first three degrees in Ferraz Supplementary Data 9. JBT014 and JBT015 correspond to I9055 and I9054. All three comparisons remain separate from the frozen control labels. Groups overlap. The regional comparison combines results within each of the four regions. The period comparison includes only the two Caribbean date groups. |
| [Summary](outputs/summary.tsv) | Each grouping partitions a panel or a specified subset. Add counts only within a single grouping and panel. The `origin` grouping separates pairs of two previous participants, two additions and one of each. The `border` grouping uses the archive country or territory field, `region` uses area pairs with California separated and `zone` uses the four broad regions. |
| [Localities](outputs/sites.tsv) | This descriptive check counts pairs with the same recorded locality in the pooled run. Columns after `unlisted_automatic` describe that subset. The strictest regional comparison requires automatic selection in both fits and one shared window under both sampling methods in both fits. The last two columns count focal pairs with at least one reference containing a local person or two local people, respectively. These checks have no role in selection. |
