# Study 40. Distinguishing inheritance boundaries from phase errors

**Advance the factored model as a read-only local boundary and orientation
diagnostic, while keeping automated whole-interval discovery experimental.**
Separating latent inheritance state from observed phase orientation—and
solving the resulting factored space on a fine `0.125 cM` grid in linear
$O(B \cdot S)$ time—reduces direct confusion between genuine sharing endpoints
and phase switches to near zero (`0/480` phase errors called as boundaries and
`0/960` boundaries called as phase errors on held-out `10 cM PDS` windows),
raises combined-event boundary localization within `0.5 cM` by `40–49`
percentage points over unchanged Study 39 at `10 cM`, and holds withheld-allele
accuracy at `98.1–98.7%` across combined events. At the same time, the model
failed the pre-registered whole-interval advancement bar (`0/8` cells passing
all three simulation gates jointly): residual short-tail extensions of partial
sharing still account for nearly all remaining false whole-interval calls
(`198/200` across all eight layout–length cells), nominal 90% boundary credible
intervals under-cover (`75.9–89.9%` layout averages), severe coverage or
marker-density loss pushes whole-interval false discovery above `5%`, and three
specific topological regimes remain algebraically indistinguishable regardless
of grid resolution.

This study extends [Study 38](../38_shared_copy/README.md) and
[Study 39](../39_phased_copy/README.md) within the broader inverted-search
program ([Study 31](../31_inverted_search/README.md)). The toolkit, earlier
studies, network edges, and classification thresholds remain untouched.

---

## 1. Two-process model and exact linear-time inference

Study 39 allowed at most one change inside a nominated window on a coarse
eight-bin grid (`0.625 cM` or `1.25 cM` spacing). Whenever an inheritance
boundary and a phase switch both fell inside the same interval, that single
cut had to represent one event at the expense of the other, dropping boundary
recovery within `0.5 cM` from `52.9%` to `34.4%` while leaving discretization
error wider than `0.5 cM` on `10 cM` spans.

Study 40 factors the latent process across uniform `0.125 cM` bins (`40` bins
at `5 cM`, `80` at `10 cM`; maximum rounding error `0.0625 cM`) into two
independent coordinates: an **inheritance state** $z_t \in \mathcal{Z}_n^{\text{phys}}$
naming which underlying chromosome copies are shared (reusing Study 38/39
single-site likelihoods, augmented with copy-continuous opposite-copy bridge
orientations so single-partner crossovers stay under constant phase), and a
**phase orientation** $\phi_t \in \{0, 1\}^k$ mapping underlying copies to
observed columns in $k \ge 1$ phased participants (`PDS`, `PSS`, `PDDS`, and
two-phased `PPS`). Five competing explanations—`continuous`, `phase_error`,
`genuine_boundary`, `combined` (allowing $s < b$, $s = b$, and $b < s$), and
`background_subgroup` (static or changing noncommon states with optional phase
switch)—compete alongside an explicit `unresolved` outcome when pooled
posterior confidence or substitution-class agreement falls below frozen
calibration thresholds.

Because inheritance states factorize across boundary cut $b$ given orientation
$\phi$, prefix and suffix `logaddexp.accumulate` (or `maximum.accumulate`)
passes compute exact marginal likelihoods (`sumprod`) and penalized maxima
(`viterbi_dp`) over all $(b, s)$ cutpoint pairs in **$O(B \cdot S)$** time
rather than explicit enumeration's $O(B^2 \cdot S)$. Similarly, a balanced
rank-2 inheritance transition matrix lets a full unconstrained factorial HMM
(`fhmm`) execute exact forward-backward inference and six-pass inclusion–
exclusion classification in **$O(B \cdot S)$** time. On unit tests
([test_model.py](test_model.py)), `sumprod` and `viterbi_dp` match explicit
cutpoint-pair enumeration to `< 1e-10` while running `33–541x` and `174–3,345x`
faster at `B = 80–160` bins ([outputs/algorithm_timing.tsv](outputs/algorithm_timing.tsv)):

| Layout (states × orientations) | Bins $B$ (`0.125 cM`) | `viterbi` (ms) | `sumprod` (ms) | `fhmm` (ms) | Explicit `enum` (ms) | `sumprod` speedup |
|---|---:|---:|---:|---:|---:|---:|
| `PDS` (`18 × 2`) | 40 (`5 cM`) | 0.36 | 2.96 | 5.94 | 151.61 | 51.2× |
| `PDS` (`18 × 2`) | 80 (`10 cM`) | 0.49 | 3.61 | 11.24 | 636.17 | 176.5× |
| `PDS` (`18 × 2`) | 160 (`20 cM`) | 0.83 | 5.14 | 22.05 | 2,778.25 | 540.8× |
| `PPS` (`20 × 4`) | 80 (`10 cM`) | 1.30 | 11.78 | 15.44 | 1,302.18 | 110.6× |
| `PDDS` (`190 × 2`) | 80 (`10 cM`) | 2.94 | 15.31 | 17.20 | 510.88 | 33.4× |

---

## 2. Calibration freeze and held-out event discrimination

We drew intact chromosome 20 haplotypes from the public 1000 Genomes
high-coverage panel (`PRJEB55077`, `158,517` unique SNPs across `0.00–111.86 cM`,
disjoint from Study 38 `chr22` and Study 39 `chr21`), keeping the Study 38/39
marker-hash separation across labeling (buckets `0–1`), withheld-allele
evaluation (bucket `2`), and thinned inference markers (buckets `3–4`, `0.01 cM`).
All hyperparameters—composite-likelihood LD inverse temperature $\hat{\tau}$,
DP penalties, FHMM rates, unresolved cutoffs, and 48 whole-interval discovery
cutoffs—were selected on `25,440` calibration trials from `JPT` and `TSI` and
frozen in [CALIBRATION.md](CALIBRATION.md) before scoring `150,000` held-out
trials across four disjoint populations (`CDX`, `FIN`, `STU`, `ACB`).

Linkage disequilibrium at `0.01 cM` thinning roughly doubled raw
log-likelihood variance, creating a sharp convex optimum at $\hat{\tau} = 0.5$
(`PDS`, `PDDS`, `PPS`) and $\hat{\tau} = 0.6$ (`PSS`). On held-out `chr20`
evaluation trials ([outputs/uncertainty_calibration.tsv](outputs/uncertainty_calibration.tsv)),
LD tempering cut multiclass negative log-likelihood roughly in half relative
to uncalibrated $\tau = 1.0$ (e.g., `0.3931 -> 0.1788` on `PDS 10 cM`,
`0.4209 -> 0.1719` on `PDDS 10 cM`) and lowered Expected Calibration Error to
`0.007–0.031` across `PDS`, `PDDS`, and `PPS` (`0.053–0.066` on sparse `PSS`,
where posteriors erred slightly on the conservative/underconfident side).
However, calibrating $\hat{\tau}$ on five-class event probabilities did not
simultaneously calibrate spatial boundary intervals: across
[outputs/localization_boundary.tsv](outputs/localization_boundary.tsv), nominal
90% boundary credible intervals covered the true boundary on average in `75.9%`
(`PPS`), `76.6%` (`PDDS`), `82.9%` (`PDS`), and `89.9%` (`PSS`) of trials
(individual scenario cells ranging `61.3–95.0%`), indicating that breakpoint
posterior widths remain too narrow on sharp transitions.

![Held-out 5-class confusion matrix, reliability calibration, whole-interval recall, and 11-condition stress sensitivity.](figures/classification_calibration.png)

Across identifiable held-out trials ([outputs/event_classification.tsv](outputs/event_classification.tsv)),
`sumprod` resolved `88.4–98.7%` of intervals at `90.0–96.3%` resolved
accuracy (`93.7–97.9%` across `ACB`, `CDX`, `FIN`, and `STU` on `PDS 10 cM`),
with near-zero confusion between pure phase switches and pure boundaries:

| Layout & span | Resolved rate | Resolved accuracy | `phase_error` called `boundary` | `boundary` called `phase_error` | Identifiable `combined` recall | Whole-interval recall (`sumprod` / Study 39) | Whole-interval FDF (`sumprod` / Study 39) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `PDS`, 5 cM | 95.8% | 91.9% | 1/480 (0.2%) | 6/960 (0.6%) | 69.9% | 87.2% / 82.3% | 2.0% / 2.9% |
| `PDS`, 10 cM | 98.6% | 95.6% | 0/480 (0.0%) | 0/960 (0.0%) | 84.7% | 99.4% / 95.0% | 3.0% / 3.1% |
| `PSS`, 5 cM | 88.4% | 90.0% | 0/480 (0.0%) | 18/960 (1.9%) | 56.4% | 63.2% / 35.6% | 3.0% / 2.6% |
| `PSS`, 10 cM | 97.0% | 94.8% | 0/480 (0.0%) | 4/960 (0.4%) | 79.6% | 96.0% / 86.0% | 4.3% / 2.9% |
| `PDDS`, 5 cM | 96.4% | 90.9% | 2/480 (0.4%) | 2/960 (0.2%) | 62.1% | 54.1% / 77.0% | 3.0% / 4.3% |
| `PDDS`, 10 cM | 97.8% | 95.7% | 0/480 (0.0%) | 0/960 (0.0%) | 80.1% | 94.6% / 94.5% | 3.4% / 2.7% |
| `PPS`, 5 cM | 96.7% | 91.7% | 0/480 (0.0%) | 4/960 (0.4%) | 68.9% | 82.7% / 75.1% | 2.2% / 2.3% |
| `PPS`, 10 cM | 98.7% | 96.3% | 0/480 (0.0%) | 1/960 (0.1%) | 87.2% | 99.2% / 95.6% | 2.8% / 2.3% |

**Why whole-interval discovery still missed the advancement gate.** Every cell
in [outputs/whole_interval.tsv](outputs/whole_interval.tsv) kept ordinary
held-out FDF below `5%` (`2.0–4.3%`), and `sumprod` raised full-interval recall
by `+4.9` to `+27.6` percentage points over unchanged Study 39 across all
three-person layouts (`PDS`, `PSS`, `PPS`). Yet on `5 cM PDDS`, marginalizing
over `175` noncommon four-person states diluted `sumprod`'s whole-interval
margin (`54.1%` recall vs. `76.4%` for `viterbi_dp` and `77.0%` for Study 39).
More fundamentally, partial-sharing boundaries still accounted for `198/200`
(`99.0%`) of remaining whole-interval false calls across all eight layout–length
cells (`17/17` on `PDS 5 cM`, `30/30` on `PDS 10 cM`, `18/19` on `PSS 5 cM`,
`40/41` on `PSS 10 cM`, `16/16` on `PDDS 5 cM`, `32/32` on `PDDS 10 cM`,
`18/18` on `PPS 5 cM`, `27/27` on `PPS 10 cM`), where a single sparse
participant left only a `~1–2 cM` nonshared tail with few opposing alleles—
showing that short-tail extension error is an information limit of sparse
single-allele tails rather than solely a phase artifact.

---

## 3. Event separation, fundamental identifiability, and stress limits

The `24,000`-trial stratified separation sweep (`Δ = s − b` from `-4.0` to
`+4.0 cM`, [outputs/separation_summary.tsv](outputs/separation_summary.tsv),
[outputs/identifiability_regimes.tsv](outputs/identifiability_regimes.tsv))
maps both where the factored model rescues combined-event localization and
where boundary and phase processes become mathematically indistinguishable.

![Combined-event detection, boundary and switch localization across event separations, and O(B S) vs O(B^2 S) runtime scaling.](figures/separation_identifiability.png)

When a phase switch and an inheritance boundary are separated by
`1.0–4.0 cM` on `10 cM PDS`, unchanged Study 39's single-change boundary
recovery within `0.5 cM` collapses to `28%` at `|Δ| = 1 cM` and `0–2%` at
`|Δ| >= 2 cM` (interval Jaccard `IoU` falling to `0.26–0.60`). Under `sumprod`,
boundary recovery stays at `62–79%` (`drop_last`) and `83–93%` (`opposite`),
phase-switch recovery reaches `90–99%` (`MAE 0.10–0.14 cM`), ordering accuracy ($s < b$ vs. $b < s$) reaches `94/100` to `100/100`, and
interval `IoU` remains `0.87–0.97`. Adding a second phased chromosome (`PPS`)
further raises `10 cM` `drop_last` combined boundary recovery from `61.3%`
(`PDS`) to `67.9%` and identifiable `drop_p` recovery from `86.6%` to `94.6%`.

Three topological conditions define **fundamental identifiability limits**,
checked algebraically in `test_model.py` and empirically across `chr20`:

1. **Phased anchor leaves sharing (`drop_p` or `bg`) with switch outside the
   shared side:** Once `P0` shares neither copy with any remaining participant,
   its column order cancels identically from every site likelihood. When the
   phase switch fell on the nonshared side or at `Δ = 0` (`PDS 10 cM`),
   `sumprod` classified `93.2–96.0%` as `genuine_boundary` and localized the
   boundary itself within `0.5 cM` in `89–95%`, while switch recovery remained
   at chance (`2–4%`). When the switch fell inside the shared side, `combined`
   detection jumped to `77.4%` (`86.6%` boundary `<= 0.5 cM` vs. `36.6%` for
   Study 39).
2. **Coincident opposite-copy crossover (`opposite`, `Δ = 0.0 cM`):** Swapping
   `P0`'s phase at the exact position where partner `S` switches from `P0`'s
   copy `A` to copy `B` yields the exact same joint distribution as keeping
   `P0`'s phase fixed while partner `D` crosses over instead. At `Δ = 0.0 cM`
   (`PDS 10 cM`), parsimony favors `genuine_boundary` on `97/100` trials (while
   still pinning the boundary to `<= 0.5 cM` on `90/100`); once separated by
   even `0.25`, `0.5`, or `1.0 cM`, `combined` recovery rises monotonically to
   `43–48%`, `72–77%`, and `94–96%`.
3. **Coincident drop-out boundary (`drop_last`, `Δ = 0.0 cM`):** Because `D`
   moves to `P0`'s other column while `S` ceases matching either column, the
   *presence* of both events remains identifiable (`95/100` classified
   `combined`, `75/100` boundary `<= 0.5 cM`, `96/100` switch `<= 0.5 cM`),
   whereas their temporal *ordering* ($s < b$ vs. $b < s$) is unidentifiable
   at `Δ = 0` and climbs from `72/100–76/100` at `|Δ| = 0.25 cM` to
   `94/100–100/100` by `|Δ| >= 1.0 cM`. (A fourth classic equivalence noted in Study 39—germline
   recombination in `P0` inherited identically by all descendants versus a
   phase switch in `P0`—remains algebraically indistinguishable from local
   allele data alone.)

**When the unconstrained FHMM outperforms single-event DP.** On single-event
benchmarks, `sumprod` beats `fhmm` on `5 cM` `combined` recall (`69.9%` vs.
`52.9%` on `PDS`) and `internal_core` `IoU`. When two phase switches occur
within a continuous shared interval ([outputs/multi_event_summary.tsv](outputs/multi_event_summary.tsv)),
however, single-switch `sumprod` is forced to absorb the second switch as a
spurious boundary on `87.1–100%` (`209/240` to `240/240`) of trials (`IoU 0.70–0.75`), whereas
unconstrained `fhmm` recovers `IoU 0.982–0.999`, estimates `E[#switches] = 1.88–2.07`
and `E[#boundaries] = 0.04–0.16`, and restricts spurious boundary calls to
`0.8–6.3%`.

**Withheld-allele readout and stress degradation.** On held-out bucket-2
heterozygous sites inside true shared intervals ([outputs/allele_reconstruction.tsv](outputs/allele_reconstruction.tsv)),
`sumprod` and `fhmm` soft orientation raise transmitted-allele accuracy over
Study 39 on every `combined` (`98.5%` vs. `95.1%` on `PDS 10 cM`; `98.7%` vs.
`94.9%` on `PPS 10 cM`; `96.6%` vs. `93.9%` on `PSS 5 cM`) and `phase_error`
(`98.5%` vs. `96.1%` on `PDS 10 cM`) comparison. Across the 11-condition
stress suite ([outputs/stress_summary.tsv](outputs/stress_summary.tsv)), `10 cM`
5-class resolved accuracy stays above `85%` under `2%` error (`95.7%`),
`55%` coverage (`93.5%`), shifted or distant references (`95.2%`, `90.6%`),
`5%` error (`90.6%`), and `5x` sparser `0.05 cM` density (`85.9%`), while
falling under `30%` coverage, `0.10 cM` thinning, or `severe` combined stress
(`73–80%`, with boundary `<= 0.5 cM` dropping to `12–31%` and whole-interval
FDF rising to `11–21%` under low coverage or distant references).

---

## 4. Empirical pedigrees, external `ancIBD`, and pedigree-free ancient phase

To test transfer outside simulation without relying on supplied phase for
labels, we inferred transmission states and real meiotic crossovers solely
from unphased Mendelian subtraction on reserved buckets `0–1`, evaluating
inference on buckets `3–4` and allele readout on bucket `2`.

![Real 1000G chr20 crossover localization, external ancIBD comparison, and withheld-allele transmission accuracy across 1000G and Västerhus.](figures/empirical_families.png)

- **1000 Genomes `chr20` nuclear, three-generation, and half-sibling families:**
  Across the five nuclear two-child families, three three-generation lineages
  (`grandparent [P], aunt/uncle [D], grandchild [S]`), and one half-sibling
  lineage (`NA19238 -> NA19240 & NA18913`), `sumprod` produced `0/125` false
  whole-interval calls on three-generation `drop_gc` and `opposite` windows
  and `0/597` (`10 cM`) and `2/597` (`5 cM`) calls on opposite-copy parental
  controls ([outputs/emp_grid_summary.tsv](outputs/emp_grid_summary.tsv),
  [outputs/emp_control_summary.tsv](outputs/emp_control_summary.tsv)). On the
  `23` (`5 cM`) and `21` (`10 cM`) real Mendelian sibling crossovers
  ([outputs/emp_crossover_summary.tsv](outputs/emp_crossover_summary.tsv)),
  `sumprod` localized `21/23` (`91.3%`, `MAE 0.23 cM`) natural `5 cM` and
  `18/21` (`85.7%`) natural `10 cM` crossovers within `0.5 cM` versus `18/23`
  (`78.3%`) and `13/21` (`61.9%`) for Study 39; when a controlled phase switch
  was placed `1.5 cM` away on `10 cM PDS`, `sumprod` recovered `16/21`
  (`76.2%`) boundaries and `16/21` (`76.2%`) phase switches marginally within
  `0.5 cM` (vs. `3/21`, `14.3%`, for Study 39), and localized **both events
  jointly within `0.5 cM` in the same window** in `14/21` trials at `1.5 cM`
  separation (`15/19` at `5 cM`), `8/21` at `0.5 cM` (`14/23` at `5 cM`), and
  `0/21` at coincidence (`1/23` at `5 cM`). Placing the controlled switch
  directly on the real crossover (`0.0 cM`) shifted `18/23` (`5 cM`) and
  `14/21` (`10 cM`) calls to `genuine_boundary` while keeping boundary
  localization at `82.6–90.5%`, empirically reproducing Identifiability
  Theorem 2 on real human chromosomes.
- **External pairwise comparison (`ancIBD`):** Running `ancIBD`
  (`hapBLOCK_chrom`, 5-state HMM with phase-jump transitions) on the same
  `chr20` family pairs ([outputs/emp_ancibd.tsv](outputs/emp_ancibd.tsv),
  [outputs/emp_ancibd_comparison.tsv](outputs/emp_ancibd_comparison.tsv))
  showed complete invariance to three controlled `25 cM`-spaced phase switches
  (because `ancIBD` itself uses a pairwise phase-jump HMM). Across the `15`
  real nuclear crossovers with a matched `ancIBD` endpoint within `3 cM`,
  multi-person `sumprod` (using unphased `D` and `80%`-sparse `S`) localized
  `15/15` within `0.5 cM` (mean `0.22 cM`) alongside full-phased-diploid
  `ancIBD`'s `12/15` (mean `0.26 cM`). Among the remaining `8` crossovers with
  no `ancIBD` endpoint within `3 cM`, `sumprod` localized `7/8` within
  `0.20 cM` (`0.01–0.18 cM`) and missed `1/8` (`HG03642` father at `108.51 cM`,
  near the telomere) by `1.28 cM`. Defining visibility via `3 cM` endpoint
  proximity is a geometric matching rule and does not by itself independently
  determine whether an unmatched crossover was an `IBD1 <-> IBD2` transition or
  an endpoint missed near the chromosome end.
- **Independent pedigree-free GLIMPSE2 ancient family (Västerhus, `chr14` &
  `chr22`):** Unlike trio-phased 1000 Genomes genomes, the medieval Västerhus
  parents (`mbv190`, `mbv111`, tested with son `mbv250` unphased and daughter
  `wes056.SG` from direct ancient single alleles) were phased by GLIMPSE2
  *without* pedigree constraints and contain multiple real switch errors per
  `10 cM`. On `10 cM` `same`-labeled windows under natural GLIMPSE2 phase
  ([outputs/emp_transmission_summary.tsv](outputs/emp_transmission_summary.tsv)),
  withheld-allele transmission accuracy rose from `72.8%` (`71.4%` TV) in
  Study 39 and `76.8%` (`78.9%` TV) in single-switch `sumprod` to **`83.6%`
  (`85.7%` TV)** in multi-switch `fhmm`—directly matching our double-switch
  simulation finding (and similarly lifting `10 cM` exchanged 1000G `PDS`
  readout from `92.3%` in Study 39 and `95.1%` in `sumprod` to `97.8%`, and
  `PPS` to `98.5%`). Because Västerhus genotypes and labels also depend on
  imputation, this check provides directional corroboration rather than an
  error-free gold standard.

---

## 5. Six unresolved historical Tàrrega challenges

After freezing calibration, we re-evaluated the six public Tàrrega challenges
from `39_phased_copy/targets.tsv` across all nine combinations of library
(`merged`, `shotgun`, `capture`) and frequency reference (`EUR`, `local`,
`pooled`), preserving `primary`, `scored`, and `interior` intervals separately
and applying no discovery cutoffs ([outputs/tarrega_summary.tsv](outputs/tarrega_summary.tsv),
[outputs/tarrega_challenges.tsv](outputs/tarrega_challenges.tsv)). All six
remain unresolved empirical diagnostics with no assumed ground truth.

![Fine-grid 0.125 cM posterior sharing and orientation profiles across six Tàrrega challenge spans (merged libraries, EUR reference).](figures/tarrega_profiles.png)

| Challenge & span | Layout (`cm`) | `ts` / `tv` | Both classes > 0 (`sumprod` / Study 39) | Merged EUR diagnostic (`sumprod`) | Merged EUR posteriors (`cont / phase / bound / comb / bg`) | Sensitivity across 9 library × reference checks |
|---|---|---:|---:|---|---|---|
| `L1 primary` (`chr2`, `HG01191`) | `PDDS` (`5.05`) | 99 / 30 | 3/9 / 0/9 | `continuous` | `0.91 / 0.02 / 0.06 / 0.01 / 0.00` | Pooled `continuous` 9/9, but `tv` margin remains negative in 6/9 (30 transversions). |
| `L2a primary` (`chr1`, `HG01174`) | `PSS` (`4.41`) | 179 / 94 | 9/9 / 8/9 | `continuous` | `0.81 / 0.07 / 0.11 / 0.02 / 0.00` | `continuous` 9/9 (`ROQ2` and `ROQ13` are related). |
| `L2b primary` (`chr1`, `HG01070`) | `PSS` (`4.19`) | 174 / 87 | 9/9 / 1/9 | `phase_error` | `0.00 / 0.73 / 0.06 / 0.20 / 0.01` | `phase_error` 9/9 (`fhmm` 9/9); switch near `208.74 cM` (`90% CI [208.12, 209.23]`). |
| `L2c primary` (`chr1`, `HG01311`) | `PS` (`12.64`) | — | Pair only | — | — | Descriptive pair check only (`ROQ4`: `779` vs `365` mismatches out of `3,337` merged sites; shotgun `813` vs `351`, capture `780` vs `365` / `3,325`). |
| `L3 primary` (`chr3`, `HG01979`) | `PDS` (`6.10`) | 185 / 65 | 2/9 / 0/9 | `genuine_boundary` | `0.00 / 0.16 / 0.56 / 0.28 / 0.00` | Wide span rejects continuity (`P < 1e-4`), splitting `unresolved` 4, `phase` 3, `boundary` 2 (`114.40 cM`, `CI [113.65, 114.52]`). |
| `L3 scored` / `interior` | `PDS` (`5.30` / `4.76`) | 164/51 · 153/45 | 9/9 · 9/9 | `unresolved` · `continuous` | `0.43/0.46/0.07/0.04` · `0.91/0.04/0.05/0.01` | `scored` stays `unresolved` 9/9 near `114.0 cM`; trimmed `interior` is `continuous` 9/9. |
| `L4 primary` (`chr7`, `HG01136`) | `PDS` (`8.30`) | 224 / 54 | 2/9 / 0/9 | `unresolved` | `0.49 / 0.20 / 0.25 / 0.05 / 0.00` | `unresolved` 7/9, `phase_error` 2/9 on wide span; `scored` (9/9) and `interior` (9/9, `5/9` `tv` positive) favor `continuous`. |

Two diagnostic shifts merit noting without over-interpreting them as
genealogical evidence. On `L2b`, Study 39 failed in `8/9` checks on its coarse
eight-bin grid, whereas fine-grid `sumprod` and `fhmm` both favor a phase
switch near `208.74 cM` (while keeping `P(common)` high across the span) in
all `9/9` checks—though `ROQ2–ROQ13` relatedness and the edge proximity of
`208.74 cM` still forbid treating `L2b` as settled continuous sharing. On
`L3` and `L4`, the explicit `unresolved` outcome behaves as designed: the wide
`primary` spans flag right-edge breaks (`L3`) or genuine ambiguity between
continuity, boundary, and phase switch (`L4`, `7/9` unresolved; `L3 scored`,
`9/9` unresolved), while the previously inspected trimmed interiors return
high continuity posteriors. On `L1`, pooled scores favor `continuous` (`9/9`),
yet `6/9` checks still fail positive transversion support on `30` transversions,
preserving Study 39's marker-class caveat.

---

## 6. Research decision for Genetic Kinship

1. **Do not promote automated whole-interval discovery yet.** Short-tail
   partial-sharing extensions remain the dominant source of false whole-interval
   calls even after factoring phase from inheritance, four-person marginal
   dilution lowers `5 cM PDDS` whole-interval recall, and low coverage or
   distant frequency references push FDF above `5%`.
2. **Develop a read-only local review and haplotype-orientation prototype
   inside Genetic Kinship.** Combining **`sumprod`** (for calibrated five-class
   event posteriors, explicit `unresolved` flags, and `0.125 cM` boundary/switch
   credible intervals) with **`fhmm`** (for multi-switch orientation tracking
   and withheld-allele readout on pedigree-free imputed or low-coverage data)
   solves Study 39's primary structural failure mode at `O(B S)` cost (`3–17 ms`
   per view). Any future toolkit integration should retain mandatory
   transitions-versus-transversions agreement checks, report calibrated
   uncertainty rather than hard single-point breakpoints, and emit explicit
   identifiability warnings whenever the phased participant drops out or an
   opposite-copy crossover coincides with a candidate switch.

[Design](DESIGN.md) · [Calibration](CALIBRATION.md) · [Reproduction and table guide](REPRODUCE.md)
