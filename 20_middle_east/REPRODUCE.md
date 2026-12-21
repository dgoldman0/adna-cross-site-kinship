# Reproducing the Middle East network

The [study design](DESIGN.md) and initial roster were frozen in `99ab750`. The first identity check raised two possible duplicate pairs. The source review, identity holds and scoring rules in `c7a5d57` precede the kinship scores. The main results and [Hajji Firuz follow-up design](hajji_firuz/DESIGN.md) were recorded in `4a686cb` before the restricted fits. The latter reuse the earlier observations.

## Checking the retained tables

Run the following commands from this directory in the complete research checkout. Python 3.13 with the standard library suffices for the first command. Set `TOOLS` to a checkout of [Genetic Network Discovery and Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/tree/08acf8cfe1549621cd51083ccb2c7f06ab7cd3c0) at revision `08acf8cfe1549621cd51083ccb2c7f06ab7cd3c0` for the second command.

```sh
python3 -B verify.py
python3 -B verify.py --builder "$TOOLS"
```

The offline check covers input references, 44,253 pairwise identity decisions, the target sets for seven fits, thresholds and interval votes, site and country summaries, family model rankings and chromosome omissions, the network links and the figure. The second command also checks the [toolkit sources](outputs/dependencies.tsv) and rebuilds the network, evidence, reach, suggestions and endpoint comparisons in a temporary directory. Both commands compare generated files byte for byte with retained outputs. These checks start from the recorded measurements. The genotype replay below recalculates the measurements themselves.

## Public inputs

The [main source manifest](outputs/inputs.tsv) and [Hajji Firuz manifest](hajji_firuz/outputs/inputs.tsv) record byte sizes and SHA-256 digests. The [assay list](outputs/people.tsv) includes individual accession numbers, skeletons, libraries, dating methods and warnings. Set `PUBLIC` to the folder containing the four listed [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) files. The neighboring rosters and controls are those of this repository at `60d9918`.

For the optional source check, save the [Soqotra workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11009077.1/NIHMS1961394-supplement-Supplementary_Data.xlsx) and [supplementary notes](https://pmc-oa-opendata.s3.amazonaws.com/PMC11009077.1/NIHMS1961394-supplement-Supplementary_Information.pdf) as `work/soqotra.xlsx` and `work/soqotra.pdf`. Place the Iranian [burial descriptions](https://pmc-oa-opendata.s3.amazonaws.com/PMC11602729.1/41586_2024_8113_MOESM1_ESM.pdf), [Bozoodpey sample table](https://pmc-oa-opendata.s3.amazonaws.com/PMC11602729.1/41586_2024_8113_MOESM4_ESM.xlsx), [Liarsang-Bon sample table](https://pmc-oa-opendata.s3.amazonaws.com/PMC12075576.1/41598_2025_99743_MOESM1_ESM.xlsx) and [supporting text](https://pmc-oa-opendata.s3.amazonaws.com/PMC12075576.1/41598_2025_99743_MOESM2_ESM.pdf) in `work` under their original filenames. Save the [2019 supplementary materials](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/2019_Science_NarasimhanPatterson_CentralSouthAsia_Supplement.pdf) as `work/narasimhan.pdf`. Set `ARC` to the [Southern Arc supplement](https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/ChalcolithicBronzeAge_Supplement%20.zip).

```sh
python3 -B verify.py --builder "$TOOLS" \
    --raw "$PUBLIC/v66.p1_1240K.aadr.PUB.anno" \
    "$PUBLIC/v66.p1_2M_compatibility.aadr.patch.PUB.ind" \
    work/soqotra.xlsx work/soqotra.pdf --iran work "$ARC"
```

The source check repeats the [selection](cohort_east.py), including the archive inventory and [excluded assays](outputs/excluded.tsv). It reconciles Soqotra specimens, libraries, reported relationships and prior segment comparisons from Supplementary Data 1, 2, 13 and 12, respectively. It also matches rows 382–383 in the Southern Arc individual table to the two F10 men. The Iranian identity review in the design and the reconciliation of names in the 2019 excavation account rely on reading the publications. The verifier checks the identity of those documents.

## Genotype replay

Use a Linux compute host with NumPy, SciPy, GCC, G++ supporting C++17 and zstdcat. Supply new output directories. The scripts verify all four archive hashes, extract the selected assays and write compact measurements. Run the jobs sequentially.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p work
nice -n 15 python3 -B -u score.py --archive "$PUBLIC" --builder "$TOOLS" \
    --out work/primary --workers 12
nice -n 15 python3 -B -u score.py --archive "$PUBLIC" --builder "$TOOLS" \
    --out work/replay --workers 9 --reverse
diff -qr work/primary work/replay
for file in work/primary/*.tsv
do
    cmp "$file" "outputs/$(basename "$file")"
done

nice -n 15 python3 -B -u hajji_firuz/refit.py --archive "$PUBLIC" \
    --out work/hajji --workers 8
nice -n 15 python3 -B -u hajji_firuz/refit.py --archive "$PUBLIC" \
    --out work/hajji_replay --workers 5 --reverse
diff -qr work/hajji work/hajji_replay
for file in work/hajji/*.tsv
do
    cmp "$file" "hajji_firuz/outputs/$(basename "$file")"
done
```

The [25 main tables](outputs/replay.tsv) and [eight follow-up tables](hajji_firuz/outputs/replay.tsv) each agreed byte for byte across worker counts and processing orders. The completed main passes took 75.7 and 87.6 seconds. The two additional passes took 14.6 and 14.2 seconds. These 192.1 seconds exclude the initial identity review, source retrieval and compact verification.

## Reading the outputs

In the portable panel, `archive_assessment` preserves the source quality assessment. The separate `review` field lists any provisional assessment, archive warning or identity concern. An unqualified pass with no flags has `review` set to `none`. In particular, I21116 from Jaher Di Aberho retains the archive assessment `Pass`, the skeletal identifier SHP375/SK7/2 in the roster and no review flag. The family file is bound to this panel's digest. The metadata change preserves all measurements, intervals and starting roles.

* Each fitted population has a pair table, a `_fit` table for the three rotations of training, validation and held-out chromosomes, a `_draws` table for marker repetitions and a `_windows` table for recurrent intervals. The windows include physical bounds on GRCh37 and observed and expected mismatch counts after dropping the indicated chromosome with the background fit held fixed. In [neighbors](outputs/neighbors.tsv) only, chromosome 18 was excluded from the fit. The [identity check](outputs/identity.tsv) used all 22 autosomes.
* The [review table](outputs/review.tsv) gives `trigger` for the score and ratio thresholds and `original` for the disposition after allele and segment checks. A `lead` must pass the thresholds and the quality, identity and allele checks. For example, NEO816 with NEO819 reached the numerical thresholds but failed the allele test. A `stable_lead` also has a joint interval in the all-marker and transversion scans covering the same 12-centimorgan window in at least 11 of 20 priority draws. The paired density draws match marker counts. The `recurrent` column counts such windows irrespective of the genome-wide thresholds. The `wider` column uses the exploratory thresholds from the design.
* The [summary](outputs/summary.tsv) includes overlapping groups. For the neighboring studies, `all` includes 1,446 contacts and both sets of controls. The geographic test uses great-circle distances, signed calendar endpoints with negative values for BCE and a gap of zero for overlapping ranges. The archive dating labels remain visible, including direct dates with warnings. The [design](DESIGN.md) describes three cases where the source paper instead gives contextual dates.
* In the [path comparison](outputs/path.tsv), `start` selects the first or second trio along I20693, I20694, I20695, I20691. Each trio uses the same [marker maps](outputs/maps.tsv) as the complete family. The maps require 14 observed references, two observations of each allele and two family calls, then 0.05-centimorgan spacing. Transversions are selected before spacing. The [model scores](outputs/histories.tsv) are natural log likelihood ratios against unrelated founders. For each relationship, the [omission analysis](outputs/omissions.tsv) uses the best compatible history after summing contributions over retained chromosomes. Zero denotes the complete map.
* The two network files share a release digest. [Panel records](outputs/panel.jsonl) contain the profiles and one qualifying interval per retained pair. [Family evidence](outputs/evidence.jsonl) includes 44 recorded relationships, the twin hold and broad possible birth ranges using ages from zero to 100 years at burial. The [suggestions](outputs/suggestions.tsv) use assay identifiers. The [endpoint comparison](outputs/endpoints.tsv) uses master identifiers and joins the outer pair to its original main result. Measured and exploratory views coincide here. Counts across views overlap.
