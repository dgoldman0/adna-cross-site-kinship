# Reproducing Study 89

[Study report](README.md) · [Registered design](DESIGN.md) · [Input hashes](outputs/inputs.tsv) · [Software versions](outputs/versions.tsv)

## Check the archived results

Run these commands from this directory in the study repository. The first three commands require only the Python standard library. The tests use NumPy. The figures use NumPy and Matplotlib.

```bash
set -euo pipefail
python3 -BS -W error verify.py
python3 -BS verify.py --participation | cmp - participation.tsv
python3 -BS verify.py --labels | cmp - labels.tsv
python3 -B -W error test_study.py
MPLBACKEND=Agg python3 -B -W error figures.py
```

The [verifier](verify.py) checks the [table hashes](outputs/checksums.tsv), hashes of the design and scoring programs, and common inputs against [Study 87](../87_mini_y_time_depth/outputs/inputs.tsv). It rebuilds the site assignments and the primary evaluation pairs from the roster, recalculates profile weights from the saved frequencies and checks the similarity scores. It recounts the orderings for the primary sample and its subsets, the gains under all 66 site omissions and the upper tail from the saved permutations. It also checks the averages of the separate one-or-more chromosome run from its per-person results. Reconstructing the underlying genotype calls, calibrating the regressions, checking the reciprocal coverage flags and regenerating the shuffled predictions require numerical replay.

The [eight synthetic tests](test_study.py) include disjoint patterns with identical histories, reversed labels, insufficient information, site separation, chromosome weighting, repeated use of people, ties and comparison of the rapid ridge update against a direct fit. They check the calculation. They do not measure power to detect specific ancient relationships.

## Public inputs

The Genetic Networks release binds the complete 45-panel GRCh37 bundle with 14,478 roster rows and 1,243,531 marker columns. Its input grid comes from [AADR v66.p1](https://doi.org/10.7910/DVN/FFIDCW). The complete bundle includes the seven Tàrrega profiles from [ENA project PRJEB107193](https://www.ebi.ac.uk/ena/browser/view/PRJEB107193). Use the exact collection and bundle below. The smaller bundle for the same release has a different roster. The registry bundle check and the Atlas loader validate the roster, map, matrix, merge manifest and release before analysis.

The [Genetic Pattern Atlas mini-Y archive](https://github.com/dgoldman0/genetic-pattern-atlas/blob/66d36809d738dd8242b968e36300d8153ad9a26f/audits/MINI_Y_REPRODUCE.md) supplies the original census, including the 93 states qualified on the catalog and reference samples. The preparation reads the summary and compressed evidence together and requires agreement with the complete strict call list by role, site, period and state. It uses the [Study 73 regional classifier](../73_regional_lineage_markers/classify_lineage_markers.py) and [Study 86 site and treatment functions](../86_mini_y_lineage_benchmark/run_study86.py). The [design](DESIGN.md) was registered at revision `0042ae281479ef1a04fddbfe15ad5fe152d998e9` before scoring.

## Numerical replay

Use a Linux compute host with fork support, Python 3.13.18, NumPy 2.5.5 and the Discovery and Atlas dependencies, including SciPy. Export absolute paths for the toolkit interpreter (`TK`), Genetic Networks (`REGISTRY`), the Genetic Network Discovery and Genetic Pattern Atlas Git repositories (`DISCOVERY` and `ATLAS`) and the Atlas archive root containing `by-manifest` and `mini-y` (`ARCHIVE`). Set `WORK` to an existing writable parent for a fresh run. Keep the registered inputs read-only. Start in the Study 89 directory.

```bash
set -euo pipefail
RUN=$(mktemp -d "$WORK/mini89.XXXXXXXX")
mkdir "$RUN/atlas" "$RUN/discovery"
git -C "$ATLAS" archive 66d36809d738dd8242b968e36300d8153ad9a26f \
    pattern_atlas audits/mini_y_prepare.py | tar -xf - -C "$RUN/atlas"
git -C "$DISCOVERY" archive ffe1594e551a1f5f306ce1114f6decdd2987febe \
    adaptive_kinship genetic_kinship genetic_network | tar -xf - -C "$RUN/discovery"
export PYTHONPATH="$RUN/atlas:$RUN/discovery"
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 NUMBA_NUM_THREADS=16
RELEASE="$REGISTRY/releases/5b5f6c49e43a5d416ecfbb9a874afc4afc3c019d36966f75db30f7582571552b"
STORE="$ARCHIVE/by-manifest/91f503e7c065c42034514d6a3eda50969a461399954da146eb641d9b5f7dca41/store"
CENSUS="$ARCHIVE/mini-y/34553f9f2629b364a6ea5685066362e7cc782c89da945a60c675413bc49e9c21"
PANEL=$(nice -n 15 python3 -B "$REGISTRY/genotype_bundle.py" "$RELEASE" \
    --bundle-id 8baa81f0ea69c0d42334b4ea3313f770f698499d59fae51043329f8eec9d2c33)
nice -n 15 "$TK" -B -W error test_study.py
replay_profiles() {
    nice -n 15 "$TK" -B -W error prepare.py \
        --release "$RELEASE" --panel "$PANEL" --store "$STORE" \
        --census "$CENSUS" --out "$RUN/input$1"
    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
        nice -n 15 "$TK" -B -W error evaluate.py \
        --input "$RUN/input$1" --out "$RUN/result$1" --workers "$2"
}
replay_profiles 1 8
replay_profiles 2 4
diff -qr "$RUN/input1" "$RUN/input2"
diff -qr "$RUN/result1" "$RUN/result2"
diff -qr outputs "$RUN/result1"
```

The first preparation took 32.8 seconds and the second 32.5 seconds on the project compute host. Evaluation took about 2 seconds per run, using eight workers and then four. These figures exclude registry verification and transfers. The prepared arrays, metadata and all 16 output files matched byte for byte. Floating-point libraries can affect exact comparisons across hosts. Check input and software identities before interpreting a difference.

## Reading the tables

* [Roster](outputs/roster.tsv), [abundance](outputs/abundance.tsv), [sample flow](outputs/flow.tsv) and [participation](participation.tsv) use zero-based roster row numbers wherever a person is identified by number. The roster lists the selected assay, treatment and dating source. Assay codes 0, 1, 2 and 3 mean 1240K, shotgun, Twist and other or unspecified. Years use astronomical numbering. The five periods split at −3000, −1000, 0 and 1000. Periods use mean dates, whereas separation uses the closest ends of the reviewed intervals. The participation table distinguishes the two roles and counts a comparison once for the later person and once for each of its two earlier candidates per direction.
* [States](outputs/states.tsv) use the Atlas cluster and fitted state number. In [histories](outputs/histories.tsv), `sample` counts people, `observed` counts people with at least one measured position and `strict` counts qualifying carriers. The two-copy model estimates `frequency` from the available draws. To obtain `mass`, combine the frequency and the pooled estimate with weights `observed` and 20, multiply the weighted mean by the square root of `sample` and normalize across cells within that scale and state. [Profiles](outputs/profiles.tsv) list the three highest weights by region and period and by country and period. Equal chromosome weighting divides a chromosome's contribution among its observed states.
* [The marker table](outputs/markers.tsv) records the transversions for affinity and the separate selection for ancestry coordinates. Mini-Y calls, variant profiles and affinity scores use only unambiguous draws. The ancestry coordinates follow Discovery defaults, which also count observed heterozygotes as half dosage. The column digests cover zero-based indices stored as little-endian signed 64-bit integers. In [pairs](outputs/pairs.tsv), `odd_joint` counts joint measurements on odd chromosomes. The `odd_` predictions use the odd background and `odd_truth` measures affinity on even chromosomes. The reverse applies to `even_`. The [rankings](outputs/rankings.tsv) and [per-person results](outputs/queries.tsv) use the predictor set as the direction label. The untrained score averages the two place-and-period similarities.
* [Peak labels alone](labels.tsv) and [participation](participation.tsv) are independent tabulations of the compact evidence. The former compares similarity of the peak distributions with similarity of the full distributions. Identical scores receive half credit. Each tie fraction and accuracy uses the same equal weighting of later sites and of people within sites as the main analysis. Scores, gains and [site omissions](outputs/omit_site.tsv) are fractions. Multiply gains by 100 for percentage points. The [decision](outputs/decision.tsv) gives the registered one-sided probability and the median and 95th percentile of [999 shuffled gains](outputs/permutations.tsv). The percentiles describe the control distribution.
