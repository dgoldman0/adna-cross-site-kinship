# Reproducing the backward search comparison

## Audit the stored results

Run these commands in this directory with Python 3.11 or later. The
offline audit uses only the standard library and the surrounding study
repository.

```sh
python3 -B -S ../12_modern_network/verify.py
python3 -B -S test_rules.py
python3 -B -S verify.py
```

Study 12 checks the historical routes, dates, interval intersections
and original screens. The small tests here exercise boundary overlaps,
masking, ranks, control matching, review costs and repeated observations.
The [offline audit](verify.py) checks the [table digests](checksums.sha256)
and [input register](outputs/inputs.tsv). It reconstructs the nominations
from their stored evidence, reverses their order, repeats selection,
checks each withheld label against Study 12, applies the historical
thresholds and regenerates the reported counts and paired changes.

The pedigree scores are sums of chromosome contributions. Each
contribution appears in 21 of the 22 single-omission scores. Summing
those scores and dividing by 21 recovers the total for the fitted history.
Adding two single-omission scores and subtracting the total then gives
the score after excluding both chromosomes. This checks the sensitivity
of the retained set at each second omission using the compact tables.

The offline checks can compare control ranks among the archived modern
pairs. Repeating selection from all 41,315 windows, remeasuring the
alleles, verifying the passing partner list against rejected alternatives
and checking the external input bytes require the numerical run.

## Rebuild the numerical tables

The [registration](DESIGN.md) is at
`a4fb65773591ac87e31e17883f5bd68f754cb896`. Use a fresh work directory
in a copy of the study with its sibling studies. The recorded run used
Linux, Python 3.13.18, NumPy 2.5.5 and a C++17 compiler available as
`g++`. The comparison compiles the pedigree calculation in a temporary
directory. The inputs below are public study products. They stay outside
the tracked result directory.

| Variable | Required source |
|---|---|
| `DISCOVERY` | Local Git checkout with the Genetic Kinship package at `cbf3c53ef5d2d75bc9f9ebb3f617ee4976099569` in genetic-network-discovery |
| `PUBLIC_STUDIES` | Public jewish-genetics Git checkout with the original placement scoring code at `c477d47614e3e3807d9678de4dc27ad62ff9866e` and the Erfurt transmission inventory at `b88c9b9402e8e7df2571ad6f99f9a3d540d19dc1` |
| `PREPARED` | Placement 08 modern files used in [Study 12](../12_modern_network/REPRODUCE.md#input-identity), derived from Behar et al. (2013), Estonian Biocentre khazar3 and Bray et al. (2010), [GSE23636](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23636) |
| `HISTORICAL` | Study 9 matrix file `medieval_jewish_and_hist_2m.npz` from the public archive and accessions PRJEB107193, PRJEB53475, PRJEB106907 and PRJEB55223 |
| `PACIFIC` | Study 3 public matrix file `pacific.npz` |
| `SNP` | The [Allen Ancient DNA Resource v66.p1](https://doi.org/10.7910/DVN/FFIDCW) marker file `v66.p1_2M_compatibility.aadr.patch.PUB.snp` |
| `TRANSMISSIONS` | Directory of 44 chromosome products from public Placement 15. Follow `modern_placement/15_erfurt_transmissions/REPRODUCE.md` at the transmission revision above. |

[Staging](stage.py) reads Git objects at the recorded revisions without
changing either checkout. The [numerical run](run.py) checks the modern
and historical files against the Study 12 hashes, reproduces the packed
matrix on 1,145,078 positions and checks the Mendelian assignments
against the transmission products. It saves the review choices and
control lists before looking up destination outcomes. Each run needs a
new directory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B -S stage.py "$DISCOVERY" "$PUBLIC_STUDIES"
run_comparison() {
    nice -n 15 python3 -B run.py --modern "$PREPARED" --matrix "$HISTORICAL" \
        --pacific "$PACIFIC" --snp "$SNP" --transmissions "$TRANSMISSIONS" "$@"
}
run_comparison --out work/forward
run_comparison --out work/reverse --reverse
diff -qr work/forward work/reverse
python3 -B -S report.py work/forward
diff -qr outputs work/forward
```

The two single-worker numerical runs took 13.23 and 12.80 seconds,
respectively, with peak resident memory of 1.73 GiB. This includes
reading and hashing prepared data, fitting, selection and testing.
It excludes upstream imputation, preparing the modern screen, file
transfer and offline reporting. All 11 numerical tables were identical
byte for byte when the order of the source routes and validation tasks
was reversed. The five derived tables come from [report.py](report.py).

## Reading the tables

- [Readback](outputs/readback.tsv) covers all original feasible routes
  before ranking. The two reference choices are `full` and `restricted`.
  The latter requires an additional pass at each Pacific endpoint against
  a reference that excludes its family. For a proposed new pair the
  original pair supplies eligibility at the origin.
- [Pedigrees](outputs/pedigrees.tsv) gives one row per trio, omitted
  chromosome and marker selection. The `sensitive` field lists further
  chromosomes whose omission changes the retained set. [Transmissions](outputs/transmissions.tsv)
  counts ambiguous, conflicting, equal and distinguishable assignments.
- [Features](outputs/features.tsv) gives original routes with a trio or
  parental observation. Zero indicates a recorded trio without a bonus.
  Missing trio membership is `NA`. [Partners](outputs/partners.tsv) gives
  the qualifying alternatives and their shared modern site counts.
  The origins, paths and underlying bounds come from the
  [Study 12 continuations](../12_modern_network/outputs/continuations.tsv).
- [Opportunities](outputs/opportunities.tsv) records the budget and
  evidence available in each queue. [Reach](outputs/reach.tsv) totals
  those queues. [Choices](outputs/choices.tsv) links every review to a
  numbered [check](outputs/checks.tsv). The original entry is `source`.
  A witness identifies the overlapping pair supporting the reviewed
  proposal. For a replacement, the witness is the original pair. A dash
  denotes a review using only the original entry. An asterisk pools all
  starting participants at an origin.
- In each check, `direct` covers the entire modern window, `local` tests
  Pacific destinations again, `portion` fields describe the surviving
  overlap and `historical` uses positions absent from both modern arrays.
  A missing half score or tract gain means an earlier condition failed.
  [Modern pairs](outputs/modern.tsv) and [controls](outputs/matched.tsv)
  identify the background substitutions.
- In the [summary](outputs/summary.tsv), `one` counts distinct starting
  participants paired with a destination. The `five` comparison counts
  distinct pair–window–destination tasks. Columns `direct`, `both` and
  `confirmed` add, successively, the entire modern window, historical
  evidence on other markers and positive modern scores on the overlap.
  The last column of evidence still leaves descent unresolved.
  Fields ending in `reviews` count charged decisions before deduplication.
  Direct failures use the original screen first and then the local check
  when required. Historical failure counts after direct success separate
  insufficient observations from scores below threshold.
- `background_direct` averages the fraction passing the destination
  screen over distinct tasks with controls. `background_both` also
  requires historical support through at least one reviewed origin.
  `background_by_review` weights each charged direct comparison equally.
- [Contrasts](outputs/contrasts.tsv) compare sets within queues and across
  all recoveries. The [difference ledger](outputs/differences.tsv) lists
  recovered units gained or lost and their supporting checks. Earlier
  gains and losses are computed separately, since a unit can change
  origin and thus earlier status while remaining a recovery overall.
  The exploratory [additional comparison](outputs/additional.tsv) lists
  expanded recoveries lacking any original route with a qualifying modern
  pair at both ends. It has no role in the registered decision.
