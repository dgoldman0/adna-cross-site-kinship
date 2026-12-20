# Comparing inheritance through a third person

Use this module after the network builder has identified a trio. Run from the `03_adaptive_kinship` directory with Python, NumPy and a C++17 compiler. Genetic Network Discovery version 0.5 supplies the family definitions and release checks. The [worked study](../../08_joint_pedigrees/README.md) supplies a complete example using public ancient DNA.

## Search before fitting

Set `BUILDER` to the Genetic Network Discovery repository. The two files below also travel together as `pacific.jsonl` and `context/pacific/pedigrees.jsonl` in the portable collection.

```sh
PANEL=../02_pacific/network/outputs/panel.jsonl
EVIDENCE=../08_joint_pedigrees/outputs/evidence.jsonl
PYTHONPATH="$BUILDER" python3 -B -m genetic_network.pedigrees "$PANEL" \
  --evidence "$EVIDENCE" --between I24576.AG I24596.AG \
  --hide I24576.AG I24596.AG --out work/intermediaries
```

Use `--via I24517.AG` instead of `--between` to list missing endpoint comparisons through that person. Use `--trio A B C` to test roles and dates for one proposed order. The optional evidence file records observations and reviewed roles, including genome-wide leads that lack a measured interval. It must match the panel digest. The commands never create a new relationship in the source panel.

## Score one prepared comparison

The study supplying a trio checks identity, technical quality, allele coding and reference selection. Its [Pacific adapter](../../08_joint_pedigrees/observations.py) demonstrates family exclusion, marker spacing and missing calls. Store only temporary local observations in a NumPy archive loadable with `allow_pickle=False`. Supply these arrays in genomic order.

| Name | Meaning |
|---|---|
| `release` | Scalar string with the canonical digest in the builder summary |
| `people`, `assays` | Three strings each, exactly matching the panel records in A, B, C order |
| `chrom`, `cm` | Autosomes 1 through 22 and genetic position in centimorgans, increasing within each chromosome |
| `ones`, `zeros` | Integer counts of the two alleles in a reference excluding all tested families, at least two of each and 14 combined |
| `calls` | One row per marker with three single-allele calls, coded 0, 1 or 2 for missing. Require two or more observed people at each site |
| `tv` | Boolean transversion mask of the same length as the map |

For a prepared object `obs` of type `Observations`, write the array file with `np.savez(path, release=panel.digest, people=ids, assays=[panel.people[x]["assay"] for x in ids], **vars(obs))`. Use consistent reference counts, orientation and map coordinates. The current reader handles single observed alleles. Diploid dosages and phased calls need their own observation model.

```sh
python3 -B -m joint "$PANEL" --builder "$BUILDER" --evidence "$EVIDENCE" \
  --trio I24576.AG I24517.AG I24596.AG --observations "$TRIO_NPZ" --out work/three
```

The command hides the outer network link, checks the identities and reports the two arms, possible histories, marker counts and fit of each model. In `assessment.tsv`, compare the unrestricted winners with those possible under the recorded roles and birth ranges. A marker disagreement remains visible even if only one history fits the roles. The direct and joint views explicitly use outer observations. The masked view assigns each site to one arm only. A score tie describes histories the observations fail to separate. All results require review.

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

For each autosome the [forward calculation](forward.cpp) sums over the two parental chromosome copies available at every informative transmission. At a genetic distance of d centimorgans the chance of switching copies is (1 − exp(−2d/100))/2. Transmissions reset between chromosomes. The [observation calculation](model.py) averages the eight possible choices of a sampled copy for each trio. These reduce to five possible partitions of the three sampled alleles by founder identity. For each partition it integrates a common allele frequency against the local beta posterior, allows a 0.5% symmetric error and marginalizes missing calls. Each marker enters once. A separate simulator transmits explicit chromosomes using Poisson crossover positions.

A score is the natural log likelihood relative to unrelated founders under the same observation assumptions. The model treats founder alleles at distinct positions as conditionally independent. Residual linkage, population structure, ascertainment and repeated searches can exaggerate the preference. The score is useful for comparing hypotheses. It has no calibrated cutoff for claiming a relative. No model reports a resolved parental copy or automatically promotes an inferred relationship.
