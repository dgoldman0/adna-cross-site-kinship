# Comparing inheritance through a third person

The [study command](__main__.py) passes each new fit to
[Genetic Kinship](https://github.com/dgoldman0/genetic-network-discovery/tree/b8868d5ee831ca3d0697f9ed5e9914a58b2b1f31/genetic_kinship)
in the Genetic Network Discovery repository. Kinship supplies marker selection,
the joint likelihoods and the path comparisons. Discovery supplies the 70 trio
histories, identity holds, roles and release checks. This study supplies the
[archive adapter](markers.py), controls and [replay records](../../18_joint_families/transversions/validation/REPRODUCE.md#check-the-current-implementation).
The [worked study](../../08_joint_pedigrees/README.md) uses public ancient DNA.

Run from `03_adaptive_kinship` with Python 3.10 or later, NumPy and g++ with
C++17. Set `BUILDER` to the root of a checkout containing both packages.
The extraction was verified at `b8868d5ee831ca3d0697f9ed5e9914a58b2b1f31`.
The historical study protocols continue to use their own recorded versions.

## Search before fitting

The two files below also travel together as `pacific.jsonl` and `context/pacific/pedigrees.jsonl` in the portable collection.

```sh
PANEL=../02_pacific/network/outputs/panel.jsonl
EVIDENCE=../08_joint_pedigrees/outputs/evidence.jsonl
PYTHONPATH="$BUILDER" python3 -B -m genetic_network.pedigrees "$PANEL" \
  --evidence "$EVIDENCE" --between I24576.AG I24596.AG \
  --hide I24576.AG I24596.AG --out work/intermediaries
```

Use `--via I24517.AG` instead of `--between` to list missing endpoint comparisons through that person. Use `--trio A B C` to test roles and dates for one proposed order. The optional evidence file records observations and reviewed roles, including genome-wide leads that lack a measured interval. It must match the panel digest. The commands never create a new relationship in the source panel.

## Score one prepared comparison

Supply observations **before marker spacing**. The [selector](https://github.com/dgoldman0/genetic-network-discovery/blob/b8868d5ee831ca3d0697f9ed5e9914a58b2b1f31/genetic_kinship/markers.py) makes two passes over the same eligible positions. The first keeps all marker types. The second considers only transversions. Each pass accepts the first position on each chromosome and subsequent positions at least 0.05 centimorgans from the last accepted position. A transition at 10.00 can therefore contribute to the first fit while a transversion at 10.02 contributes to the second. The maps overlap and the fits share evidence. Never add their scores.

The study supplying the observations checks identity, technical quality, allele coding, duplicate positions and reference selection. Keep the arrays in genomic order in a temporary NumPy archive loadable with `allow_pickle=False`.

| Name | Meaning |
|---|---|
| `release` | Scalar string with the canonical digest in the builder summary |
| `people`, `assays` | Ordered strings matching the panel records in trio order, or in complete path order with `--path` |
| `marker_stage` | Scalar string `unspaced` for a new file |
| `bp` | Optional positive integer positions, strictly increasing within chromosome |
| `chrom`, `cm` | Integer autosomes 1 through 22 and genetic positions in centimorgans, nondecreasing within chromosome |
| `ones`, `zeros` | Integer counts of the two alleles in a reference excluding all tested families, at least two of each and 14 combined |
| `calls` | One row per marker and one column per person. Use integer allele codes 0 and 1, with 2 for a missing call |
| `tv` | Boolean transversion mask of the same length as the map |

The selector requires at least two observed people and the stated reference counts before spacing. For Python imports, put the Discovery checkout on `PYTHONPATH` or install Genetic Kinship. For a decoded [Study 8 archive](../../08_joint_pedigrees/observations.py), use the following adapter with the panel, the ordered identifiers and the output file path. It removes the representative of each tested family once and preserves nearby sites. The archive adapter requires coverage on all 22 autosomes. For studies that reserve chromosomes to select the relatives, supply only the evaluation chromosomes in the scoring file.

```python
import numpy as np
from joint.markers import from_archive

data = from_archive(archive, ids)
np.savez(path, marker_stage="unspaced", release=panel.digest, people=ids,
         assays=[panel.people[x]["assay"] for x in ids], **data)
```

Use single-allele observations throughout. Diploid dosages and phased calls need their own observation model. Set `TRIO_NPZ` to the resulting file for these three people.

```sh
python3 -B -m joint "$PANEL" --builder "$BUILDER" --evidence "$EVIDENCE" \
  --trio I24576.AG I24517.AG I24596.AG --observations "$TRIO_NPZ" --out work/three
```

The command hides the outer network link, checks the identities and reports the two arms, possible histories, marker counts and fit of each model. In `assessment.tsv`, compare the unrestricted winners with those possible under the recorded roles and birth ranges. A marker disagreement remains visible even if only one history fits the roles. The direct and joint views explicitly use outer observations. The masked view assigns each site to one arm only. A score tie describes histories the observations fail to separate. All results require review.

The summary records the input digest, spacing, counts and SHA-256 digests of the selected zero-based row indices in little-endian signed 64-bit format. Of the `tv_sites` positions selected in the second pass, `tv_shared` also occur among the `tv_in_all` transversions on the first map. With no usable transversions the command preserves the all-marker scores and reports missing transversion scores.

**Earlier files.** The original `Archive.observe` applied spacing before export. Rebuild those inputs from the decoded calls to recover discarded sites. Files without `marker_stage` produce a warning and an `unspecified` input stage. The command can select only among supplied rows. For exact replay of a previously spaced trio, use the same arguments with `python3 -B -m joint.legacy`. The [registered studies](../../18_joint_families/transversions/validation/README.md) retain their original measurements.

With both packages installed, use `python3 -m genetic_kinship network`
in place of `python3 -m joint` and omit `--builder`. The separate `path`
command fits an assumed parent–child path without a panel. That mode
omits the panel's identity holds, roles and date checks. Use `network`
for reviewed panel comparisons.

In Python, `genetic_kinship.fit_trio(data, models=families())` takes the
models from `genetic_network.pedigrees.families`. Without explicit models
the function assumes two parent–child links and tests five histories.
The earlier `joint.inference.scores` remains available for reproducing
the transversion subset of a single spaced map.

## Add relatives along a parent–child path

For a reviewed path of four to six distinct people, add `--path` with the complete ordered list. The target trio must appear consecutively in that order. Each adjacent pair needs a `parent_child` record in the panel's evidence file. An identity hold between any two people blocks the calculation. For a five-person example, set the variables below to identifiers in your panel and supply a file with five columns of calls in the same order.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m joint "$PANEL" --builder "$BUILDER" \
  --evidence "$EVIDENCE" --trio "$B" "$C" "$D" --path "$A" "$B" "$C" "$D" "$E" \
  --observations "$FAMILY_NPZ" --out work/family
```

The ordinary trio report still concerns B, C and D. The separate [path diagnostic](https://github.com/dgoldman0/genetic-network-discovery/blob/b8868d5ee831ca3d0697f9ed5e9914a58b2b1f31/genetic_kinship/diagnostic.py) asks how B and D might be related given the parent–child links. It compares the trio, each adjacent quartet containing it and the complete path. Each view integrates the available calls once per marker. The two maps stay fixed across views, using eligibility across the complete path. The ordinary trio report selects positions using the trio alone with the same outside reference. Its marker counts can therefore differ. The path diagnostic uses all supplied chromosomes and performs no search for additional relatives.

* `path_markers.tsv` records the two maps, the tie tolerance of 0.00001 and the descriptive margin of two natural log likelihood units.
* `path_assessment.tsv` reports the leading and retained relationships for every window and marker set. The possibilities are full siblings, half siblings, grandparent and grandchild, or two parents of a common child. Each relationship takes the score of its best history. A view with no informative calls for a person reports insufficient data.
* `path_histories.tsv` gives each [history](../../18_joint_families/extension/REPRODUCE.md#selection-measurement-and-controls), its score, loss from the best fit and contributions by chromosome. The `left` column is the zero-based start of a window of `n` people. Within that window, `0>1` means the first person is a parent of the second. Indices at or above `n` denote unsampled parents. Chromosomes without informative sites have value `NA`.

The path calculation hides parental direction, age and sex. Compare its alternatives with the records before interpreting them. Its [simple family histories](../../18_joint_families/extension/outputs/histories.tsv) omit additional relationships between founders. The [Mödling family](../../18_joint_families/transversions/validation/README.md#one-family-with-two-paths-of-descent) illustrates the resulting risk. The calendar review below applies only to the ordinary trio. Neither calculation changes the network.

## Check the command

From `03_adaptive_kinship`, run the [synthetic checks](../../08_joint_pedigrees/test_markers.py) with the same network builder. They compare the extracted trio and path calculations against the archived implementations and cover marker collisions, missing calls, reference exclusions, identity holds and the six-person command.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B ../08_joint_pedigrees/test_markers.py "$BUILDER"
```

The path calculation evaluates at most 24 distinct pairs of reference counts at a time, then returns each marker to genomic order before modelling recombination. The [public data replay](../../18_joint_families/transversions/validation/REPRODUCE.md#check-the-current-implementation) checks the resulting maps and likelihoods against the registered measurements.

## Review a revised chronology

After the fit, use Genetic Network Discovery 0.6 and the [calendar review](../METHOD.md#review-dates-after-scoring)
to try reviewed burial and age estimates. Point `DATES` at a calendar file bound
to this exact panel. Without `--dates`, the review uses the supplied birth
records followed by the panel dates where birth records are absent.

```sh
python3 -B temporal.py --builder "$BUILDER" --panel "$PANEL" --evidence "$EVIDENCE" \
  --joint work/three --dates "$DATES" --out work/three-dated
```

Use the original evidence file if the fit used one. The program checks the
release, masked endpoints and original constraints and reproduces the
assessment from the saved scores. It then evaluates the probability that all
sampled years fit each family configuration under the supplied calendar
assumptions. Each person has one birth year throughout a history. Unobserved
generations need a feasible assignment. Their number of possible assignments
adds no weight. Read `chronology.tsv` for these compatibility values and
`dated_assessment.tsv` for the best genetic fits among the feasible histories.
The original scores and decisions remain available unchanged.

## What the middle person can resolve

Hiding the recorded A–C relationship tests whether the search can find B. The joint fit can still compare A and C at every position where both have a call. To test what the two relationships with B contribute on their own, use the masked view (`arms` in the tables). Check that `ac` is zero. Each retained site then contributes either A–B or B–C observations.

In that view the model gave equal scores to two histories. In one, A was an ancestor of B and B an ancestor of C. In the other, A and C were ancestors of B through different parents. The tie held in all 832 simulated trios on [the Guam marker map](../../08_joint_pedigrees/outputs/recovery.tsv) and again in all 832 on [the Mödling map](../../08_joint_pedigrees/moedling/outputs/recovery.tsv). It concerns the tested single-allele model and mask. A weak direct comparison can still contain information that the mask removes.

Report the tie even when the search ranks B first. If dates or recorded parental roles resolve the direction, state which constraint did so. A route alone establishes neither direct kinship between A and C nor transmission of the same chromosome copy.

## Model

For each autosome the [archived trio calculation](forward.cpp) sums over the two parental chromosome copies available at every informative transmission. At a genetic distance of d centimorgans the chance of switching copies is (1 − exp(−2d/100))/2. Transmissions reset between chromosomes. The [archived observation calculation](model.py) averages the eight possible choices of a sampled copy for each trio. These reduce to five possible partitions of the three sampled alleles by founder identity. For each partition it integrates a common allele frequency against the local beta posterior, allows a 0.5% symmetric error and marginalizes missing calls. Each marker enters once. A separate simulator transmits explicit chromosomes using Poisson crossover positions.

A score is the natural log likelihood relative to unrelated founders under the same observation assumptions. The model treats founder alleles at distinct positions as conditionally independent. Residual linkage, population structure, ascertainment and repeated searches can exaggerate the preference. The score is useful for comparing hypotheses. It has no calibrated cutoff for claiming a relative. No model reports a resolved parental copy or automatically promotes an inferred relationship.
