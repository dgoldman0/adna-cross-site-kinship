# Can Adaptive Kinship run outside the study repository?

**Yes.** The [extraction experiment](prepare.py) builds a small Python
package that screens a prepared panel without the Viking pilot, benchmark
directories, study results or a Discovery installation. The installed
package reproduced the original results on a synthetic panel and the
stability decisions recorded in five benchmark fits. The study commands
still use their original code.

## Which parts depend on the studies?

[The genome-wide fit](../adaptive.py) learns the background from the
supplied people and markers. The regional calculation uses those same
people to estimate corrections in 10-centimorgan windows. Neither
calculation needs a Viking reference population. Two implementation
details account for most of the coupling.

1. For a segment check, the current screen verifies the digest of the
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

The candidate extracts the original C model and four Python functions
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
text substitution or execution of a study script at run time. For a
permanent package, maintain the staged modules directly in the toolkit.
Keep this extraction recipe here as a reproducible comparison with the
original code.

## Evidence from the test installation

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

## Proposed transfer to Genetic Network Discovery

Keep Adaptive Kinship independently installable alongside Genetic
Kinship. This keeps NumPy, SciPy and the native compilers optional for
people who only search existing networks. Retain the pairwise model
with the screen for the initial comparison. The existing Genetic
Kinship package already supplies the joint models for three to six
people.

| Destination | Responsibilities |
|---|---|
| Adaptive Kinship package | Panel validation, background learning, regional corrections, pairwise segment model, repeated selections, matched comparisons, read summaries and the existing pairwise model |
| Study repository | Archive extraction, group definitions, identity review, published controls, exclusions, benchmark digests, geographic interpretation, dated evidence and registry exports |
| Existing Discovery and Genetic Kinship packages | Network searches, chronology, lineage comparisons and joint pedigree fits |

The old Viking archive uses object arrays for its IDs and roles. The
[study loader](../panels.py) permits them only for one exact archive
digest. The candidate always disables pickle loading. The existing
[public panel preparation](../prepare_public.py) already writes string
IDs and a marker-map digest, which supplies the portable input format.
Keep legacy conversion on the study side.

For a first consumer, the [Silk Road scorer](../../28_silk_road/score.py)
can import the modules from `adaptive_kinship`, remove the pilot argument
from `stability.execute` and record the package manifest alongside the
input checksums. The [cohort preparation](../../28_silk_road/cohort.py)
also records the pilot and needs the same provenance change. Keep the
historical revision intact. Before switching active studies, repeat the
original genotype fits with the same numerical environment and compare
pair eligibility, scores, intervals, votes and reference exclusions.
Investigate any difference in scientific results separately from changes
in file provenance.
