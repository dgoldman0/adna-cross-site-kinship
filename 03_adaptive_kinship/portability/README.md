# Adaptive Kinship in Genetic Network Discovery

Adaptive Kinship 0.1.0 runs independently of the Viking pilot, the study
directories and the two other toolkit packages. It accepts a prepared
panel and provides `screen`, `stability` and `background` commands. The
original study commands still use their historical code. The [extraction
experiment](prepare.py) below preserves the first comparison with that code.

## What changed in the five fits?

The installed package reproduced the original results from the public
genotypes. The [replay](replay.py) checked each roster, packed archive
and marker map against the [input register](../outputs/stability/inputs.tsv).
It recomputed chromosome statistics, group memberships, screen decisions
and regional corrections. All 60 screen tables and five regional window
tables matched byte for byte. For all 612,823 scored comparisons, the
eligible pair indices, regional factors, ratios, standardized scores and
trigger flags matched the saved arrays exactly. The pooled Pacific fit
and its two period fits include some of the same people and pairs.

| Fit | Possible pairs | Scored pairs | Previously qualifying pairs retested | Stable |
|---|---:|---:|---:|---:|
| Pooled Pacific | 45,451 | 41,642 | 179 | 162 |
| Early Pacific | 3,081 | 2,712 | 30 | 29 |
| Late Pacific | 24,753 | 22,718 | 126 | 113 |
| Medieval | 630 | 594 | 5 | 5 |
| Viking | 593,505 | 545,157 | 65 | 62 |
| Total across fits | 667,420 | 612,823 | 405 | 371 |

The [original qualifying comparisons](../outputs/location/positives.tsv)
from the combined regional model include direct controls outside the
automatic screen. Retesting these pairs in reverse order reproduced all six
[stability tables](../outputs/stability) byte for byte. These include
16,200 marker draws, 8,924 rows of interval support and 34 unstable results.
The counts describe agreement on development data. They provide no
independent estimate of the method's accuracy in a new population.

## Did the background comparisons change?

The separate [background check](replay.py) supplied the toolkit with
identifiers, roles, damage restrictions and the registered pair exclusions.
It withheld geographic labels, study-only diagnostic pairs and read counts.
The package repeated the measurements for 41,642 pooled Pacific comparisons
and 594 medieval comparisons. It excluded 128 and seven pairs, respectively,
from the corresponding reference samples.

All 1,100 automatic Pacific results and all 36 medieval results agreed
with the [archived measurements and ranks](../outputs/background/pairs.tsv).
For the 266 pairs with joint segment support, the [ordered reference
lists](../outputs/background/audit.tsv) matched under all three comparison
methods. The test compared the reference pool summaries and the lists for
those shared targets. The full matrices also contain diagnostic pairs in
the study version, so their file digests are outside this comparison.
This check covers two of the five background panels. The migration tests
did not repeat the original read extraction or pedigree simulations.

## Reproduce the toolkit comparison

The tested source is Genetic Network Discovery revision
`b63a7d817705132adc9fe55aa152e98bd26c5470`. The SHA-256 digest of
`adaptive_kinship/implementation.tsv` is
`37a8fe9fe0d5e855cbcf1f618c542b4caabebd0619110ff7cfc5282b44f99000`.
The benchmark installation and the final distribution contained identical
Python and native sources. The benchmark wheel had SHA-256 digest
`76b9a1d53f54023d40a0808fd2c451c5a0d1980a571b6fe46efd95747616f271`.
Only the package description and wheel file register changed in the
final wheel, which has SHA-256 digest
`f618a57c3dc42501059ea33084541a61095a3866dfe3203a652d32a4fb47f002`.
The wheel check also repeated the synthetic comparison, study controls and
recount of saved Dulan draws described below.

From this directory, set `wheel` to the path of the toolkit's
`adaptive_kinship-0.1.0-py3-none-any.whl`. The first command installs
the supplied wheel in temporary storage and needs no genotype archives.
The genotype checks require the [prepared public panels](../METHOD.md#reproduce-the-three-studies),
the [two period panels](../../02_pacific/adaptive/PERIODS.md#reproduction)
and the [original regional arrays](../REGIONAL.md#reproduction-and-records)
in the study work directories. Install the wheel in a dedicated environment
for those checks. Use fresh output directories.

```sh
python3 -B -S verify.py --wheel "$wheel"
python3 -m pip install "$wheel"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
root=../..
map="$root/02_pacific/work/v66.p1_2M_compatibility.aadr.patch.PUB.snp"
nice -n 15 python3 -IB replay.py --root "$root" --snp "$map" \
    --workers 6 --out ../work/toolkit-fits
nice -n 15 python3 -IB replay.py --root "$root" --snp "$map" \
    --workers 8 --background --out ../work/toolkit-background
```

The five fits and marker checks took 268 seconds with six workers. The
two background checks took 219 seconds with eight workers. Both used
Python 3.13, NumPy 2.5.5 and SciPy 1.18.1.
The comparison reads the saved regional arrays only after computing the new
fit. It writes fresh moments and tables beneath the requested directory.

## Which parts of the historical code depend on the studies?

[The genome-wide fit](../adaptive.py) learns the background from the
supplied people and markers. The regional calculation uses those same
people to estimate corrections in 10-centimorgan windows. Neither
calculation needs a Viking reference population. Two implementation
details account for most of the coupling.

1. For a segment check, the study screen verifies the digest of the
   [Viking Stage 2 script](../../01_viking_age_pilot/stage2_cross_site_p0_and_phmm_screen.py),
   copies and executes the script, then calls two functions. Its
   [regional adapter](../regional_segments.py) also reads the source of
   the pair function and substitutes a different marker expectation.
   The stability check substitutes the marker selection as well.
2. The [regional](../regional.py), [location](../location.py),
   [stability](../stability.py) and [background](../background.py)
   modules import study paths and benchmark drivers even for a new
   panel. Their public calculations need the numerical functions,
   input arrays and caller-supplied paths. The study names, published
   controls, tables and figures belong to the corresponding studies.

The extraction experiment collects the original C model and four Python functions
for compilation, allele balance, joining neighboring intervals and
scoring a pair. The ordinary call takes an array of marker expectations
and uses the original thinning rule. The regional call can supply a
function of marker type, chromosome, slice bounds and selected indices.
The stability calculation also supplies a marker selector. Both the
emission and the interval likelihood use the resulting expectation
vector. The two extension points preserve the order of operations in
the original calculation.

The [one-time preparation script](prepare.py) selects definitions and
makes checked edits against a single Git revision. The staged package
consists of ordinary source files. It performs no source inspection,
text substitution or execution of a study script at run time. The
toolkit now maintains those modules directly.

## Evidence from the original extraction experiment

The [verification command](verify.py) builds a wheel offline, installs it
under a temporary directory and checks the digests of 17 Python modules
and five native source files. It runs 38 unit tests and compares the
original code and the installation in separate Python processes with a
blank working directory and one numerical thread.

| Check | Observed result | Scope |
|---|---|---|
| [Synthetic panel](probe.py) with 32 people and 22 autosomes | 435 of 496 pairs scored, 31 withheld for low overlap and 30 for damage | Direct comparison from packed genotypes through the screen |
| Deliberate controls | One stable segment, one genome-wide lead without a stable segment and one identity review | All three decisions agreed |
| Regional fit, marker repeats, background and pairwise path | 41 files and 435 checkpoint rows identical byte for byte | Includes 20 priority draws and 20 density controls for the qualifying pair, the 31-model list and one synthetic path |
| [Five archived fits](../outputs/stability/pairs.tsv) | Recovered 371 stable and 34 unstable results and all 8,924 support rows from 16,200 saved draws | Recount from stored intervals |
| [Dulan study](../../28_silk_road/dulan/README.md) | BB2005 and BB2011 received 19 of 20 priority votes in the main fit and 12 of 20 with the Nepal references | Two fits of one pair, using the 80 available draws |

The [saved-data check](saved.py) starts after marker selection and
segment measurement. It cannot validate the preceding genotype fits.
The experiment did not repeat the full public genotype benchmarks or
the pairwise pedigree simulations. It establishes portability and
agreement on the tested inputs. It provides no new biological evidence.

The one differing output file was the background analysis input
register. The new register identifies the package implementation
manifest in place of the Viking script. The checkpoint directory also
changes with the implementation digest. The verifier checks both
differences explicitly. The old checkpoints remain usable for the
old implementation.

## Reproduce the experiment

Use a Linux checkout containing the original screening code at
`4a68a9e15f4f22676a75760375e699677a86081b` and the later Dulan tables
at `231baa8931d92b3dc46bdff6e001af4346d313b7`. The verification run used
Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, setuptools 78.1.1,
wheel 0.45.1, pip and GCC/G++ 13.3.0. The original multiprocessing
code uses the fork start method. The test installation retains that
requirement. The complete check took about 16 seconds on the test
machine.

From this directory, run one of the following commands. The second
keeps the generated sources, wheel and comparisons in a fresh directory
under the study's ignored work area.

```sh
python3 -B -S verify.py
python3 -B -S verify.py --out ../work/portability
```

To inspect the candidate sources without running the tests, use
`python3 -B -S prepare.py ../work/package-source`. Preparation and
verification read committed files from this repository. The generated
package needs only its own code, NumPy, SciPy, the native compilers and
the supplied panel. Its version is `0.0.0+rehearsal`. It exposes Python
functions for testing and has no release command-line interface.

## Responsibilities after the transfer

People who only search existing networks can continue to use Discovery
with the Python standard library. Adaptive Kinship includes the pairwise
model. Genetic Kinship supplies joint models for three to six people.

| Destination | Responsibilities |
|---|---|
| Adaptive Kinship package | Panel validation, background learning, regional corrections, pairwise segment model, repeated selections, matched comparisons, read summaries and the existing pairwise model |
| Study repository | Archive extraction, group definitions, identity review, published controls, exclusions, benchmark digests, geographic interpretation, dated evidence and registry exports |
| Existing Discovery and Genetic Kinship packages | Network searches, chronology, lineage comparisons and joint pedigree fits |

The old Viking archive uses object arrays for its IDs and roles. The
[study loader](../panels.py) permits them only for one exact archive
digest. The toolkit always disables pickle loading. The existing
[public panel preparation](../prepare_public.py) already writes string
IDs and a marker-map digest, which supplies the portable input format.
Keep legacy conversion on the study side.

For a first consumer, the [Silk Road scorer](../../28_silk_road/score.py)
can import the modules from `adaptive_kinship`, remove the pilot argument
from `stability.execute` and record the package manifest alongside the
input checksums. The [cohort preparation](../../28_silk_road/cohort.py)
also records the pilot and needs the same provenance change. Keep the
historical revision intact. Before switching an active study, repeat its
original genotype fits with the same numerical environment and compare
pair eligibility, scores, intervals, votes and reference exclusions.
Investigate any difference in scientific results separately from changes
in file provenance.
