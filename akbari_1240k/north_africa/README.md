# Akbari comparisons with North Africa

The [Carthage investigation](RESULTS.md#the-carthage-burials) asks whether
people buried there have identifiable relatives among the new captures.
The [southwest investigation](RESULTS.md#the-southwest-group-and-the-maghreb)
examines why so many people share genetic variants with prehistoric
North Africans. It also considers possible relatives within the southwest
group. The public records leave the new individuals’ burial sites unknown.

## Evidence

The [design](DESIGN.md) distinguishes the original tests from the
exploratory comparisons with Nubia and within the southwest group.
The [comparison lists](outputs/targets.tsv) identify each pair, the
purpose of each test and the number of markers observed in both people.
The [sample records](outputs/people.tsv) retain the broad regional
labels and dates from the original sources. The [groups](outputs/groups.tsv)
give the exact membership of each population and comparison pool.

The analysis uses observed genotypes from [Akbari et al., release 4](https://doi.org/10.7910/DVN/7RVV9N)
and the historical profiles in the [joint screen](../screen/README.md).
The [input hashes](outputs/inputs.tsv) identify the Genetic Networks release,
its registered genotype bundle, the saved fit and both published workbooks.
The [run records](outputs/manifests.tsv) identify the subset and settings
used in each comparison. No result here changes the registry.

## Reproduction

Run `python3 -BS verify.py` here to check the tracked evidence offline.
This checks source and result hashes, group selections, controls, pair
decisions and physical overlaps. It recalculates the population estimates
and uncertainties from the chromosome totals. Rebuilding from the calls
also repeats the rankings and individual omissions.

For a rebuild use Python 3.11 or later with the [intake environment](../README.md#reproduction).
Set `REGISTRY` and `DISCOVERY` to the same checkouts. The analysis used
Discovery revision `c8ce6a219d297095e39413d5c6535008dccb0912`, Adaptive
Kinship 0.6.0, Genetic Kinship 0.2.7, Discovery 0.10.0 and NumPy 2.5.5.
Set `PYTHON` to the interpreter and export the following paths.

| Variable | Input |
|---|---|
| `BASE` | The `first/` directory of the [original three-screen run](../screen/README.md#evidence-and-reproduction), including the joint panel, embedding and score arrays |
| `RINGBAUER` | [Ringbauer et al. supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC12226237.1/NIHMS2078714-supplement-Supplementary_Tables.xlsx) |
| `AKBARI_TABLES` | [Akbari et al. supplementary tables](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41586-026-10358-1/MediaObjects/41586_2026_10358_MOESM3_ESM.xlsx) |

Run `bash reproduce.sh work/rebuild` with a fresh destination. Preparation
checks the archived inputs before extracting any genotypes. The pair
tests use two workers and the saved joint fit. The final step checks
the rebuilt tables in `work/rebuild/results/`. Genotypes and intermediate
arrays stay outside Git.
