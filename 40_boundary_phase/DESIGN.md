# Study 40. Can we distinguish inheritance boundaries from phase errors?

This is a pre-registered exploratory study preceding any toolkit change. It
extends [Study 38](../38_shared_copy/README.md) and
[Study 39](../39_phased_copy/README.md) by factoring the latent chromosome
model into two independent processes—**inheritance state** and **phase
orientation**—and testing whether they can be separated cleanly when either or
both events occur within the same interval.

Do not modify the toolkit (`genetic-network-discovery`, `genetic_kinship`,
`adaptive_kinship`), existing studies, network edges, or classification
thresholds. Freeze all model hyperparameters, LD temperature weights, and
operating cutoffs on the calibration populations before evaluating held-out
populations, empirical pedigrees, external segment comparisons, or historical
challenges.

---

## 1. Research questions and core hypotheses

Study 39 showed that retaining phase selected the transmitted parental allele
at 98.9% of informative sites inside known shared regions, yet 49 of 52
ordinary false interval discoveries extended partial sharing past its endpoint,
and breakpoint recovery within 0.5 cM fell from 52.9% to 34.4% once an
additional phase switch was introduced—because the Study 39 model allowed at
most one change per interval on a coarse 8-bin grid (0.625 cM or 1.25 cM
spacing).

Study 40 asks four linked questions:

1. **Event discrimination:** Given a nominated 5 or 10 cM interval and mixed
   phased (`P`), unphased diploid (`D`), and sparse single-allele (`S`)
   observations, can a factored two-process model separate five competing
   explanations—**continuous sharing**, **phase error**, **genuine boundary**,
   **combined event** (both boundary and phase switch), and **background or
   subgroup sharing**—while retaining an explicit **unresolved** outcome?
2. **Algorithmic efficiency and calibration:** On a fine breakpoint grid
   (`0.125 cM`, eliminating discretization artifacts for 0.5 cM localization),
   what statistical and computational advantages do exact $O(B \cdot S)$
   dynamic programming (`viterbi_dp`), exact cutpoint-marginalized sum-product
   DP (`sumprod`), and a full unconstrained factorial HMM (`fhmm`) offer over
   explicit cutpoint-pair enumeration (`enum`) and the unchanged Study 39 model?
3. **Identifiability limits:** Under what inheritance topologies and event
   separations $\Delta = s - b$ (including coincident events $\Delta = 0$ and
   both orderings $s < b$ vs. $b < s$) do an inheritance boundary and a phase
   switch become mathematically or practically indistinguishable?
4. **Empirical and historical transfer:** How does the frozen model behave on
   real Mendelian-labeled transmissions and crossovers (1000 Genomes nuclear,
   three-generation, and half-sibling families on a fresh chromosome `chr20`,
   plus the independent pedigree-free GLIMPSE2-phased medieval Västerhus
   family), compared against an external diploid IBD caller (`ancIBD`), and on
   the six unresolved historical Tàrrega challenges from Study 39?

---

## 2. Public inputs, data separation, and marker partitioning

### 2.1 Modern high-coverage panel (`chr20`, GRCh38)

Use the public 1000 Genomes Project high-coverage phased panel (`PRJEB55077`,
GRCh38), pedigree (`1kGP.3202_samples.pedigree_info.txt`), and Phase 3
population labels (`integrated_call_samples_v3.20130502.ALL.panel`). Use
**chromosome 20**—completely disjoint from Study 38 (`chr22`) and Study 39
(`chr21`).

Retain unique, fully called, phased biallelic SNPs (`ACGT`, `REF != ALT`) with
`INFO/AF` in `[0.05, 0.95]` and finite monotonic `INFO/CM`. Verify pedigree
alignment across all 3,202 samples and verify that every individual has a
distinct unphased chromosome profile.

Exclude every individual appearing as a parent or child in `pedigree.txt`
(including incomplete trios) from simulated founders and population frequency
references. Within each eligible population, take the first 40 eligible
individuals (sorted by ID) as the allele-frequency reference and the remaining
individuals as simulation donors (requiring at least 8 donors so 4-person
trials can sample $2n = 8$ distinct founders without replacement).

Pre-registered disjoint population split (verified from the public pedigree
and population tables before downloading or scoring `chr20`):

| Role | Population | Superpopulation | Eligible unrelated | Frequency ref | Simulation donors | Prior use in Studies 38–39 |
|---|---|---|---:|---:|---:|---|
| Calibration (`TRAIN`) | `JPT` | EAS | 104 | 40 | 64 | Calibration (chr22, chr21) |
| Calibration (`TRAIN`) | `TSI` | EUR | 107 | 40 | 67 | Calibration (chr22, chr21) |
| Evaluation (`TEST`) | `CDX` | EAS | 93 | 40 | 53 | New |
| Evaluation (`TEST`) | `FIN` | EUR | 99 | 40 | 59 | Study 38 only (chr22) |
| Evaluation (`TEST`) | `STU` | SAS | 88 | 40 | 48 | New |
| Evaluation (`TEST`) | `ACB` | AFR | 56 | 40 | 16 | New |

### 2.2 Marker partitioning and breakpoint grid

Reuse Study 38/39's deterministic position hash (`hashed(pos) % 5`) so
labeling, inference, and withheld-allele evaluation never share physical
markers:

- **Buckets 0 and 1:** Reserved strictly for unphased Mendelian transmission
  and crossover labeling in real families.
- **Bucket 2:** Reserved strictly for withheld-allele reconstruction evaluation.
- **Buckets 3 and 4:** Reserved strictly for model inference/detection,
  thinned to at most one marker per `0.01 cM` bin per substitution class
  (`ts` transitions, `tv` transversions) by hash priority. Density-sensitivity
  sweeps additionally thin buckets 3–4 at `0.05 cM` and `0.10 cM`.

Use complete nonoverlapping `5 cM` and `10 cM` windows aligned to multiples of
the window length across `chr20`. Discretize each interval into uniform
**`0.125 cM` bins** ($B = 40$ bins / 39 internal cutpoints for `5 cM`; $B = 80$
bins / 79 internal cutpoints for `10 cM`; maximum grid rounding error
`0.0625 cM`, one-eighth of the `0.5 cM` localization threshold). For arbitrary
historical or empirical spans of length $L$ cM, use $B = \max(16, \mathrm{round}(L / 0.125))$.

### 2.3 Empirical pedigrees and external caller inputs

1. **1000 Genomes `chr20` nuclear families (5 two-child families):**
   Same five two-child families on a fresh chromosome (`chr20`), yielding
   Mendelian-labeled `same`, `opposite`, and real meiotic `crossover` windows
   without using supplied phase.
2. **1000 Genomes `chr20` three-generation and half-sibling families (4
   extended families, newly leveraged in Study 40):**
   - Three 3-generation lineages (`HG00656/HG00657 -> HG00658, HG00702 -> HG00703`;
     `NA19660/NA19661 -> NA19662, NA19685 -> NA19686`;
     `NA19679/NA19678 -> NA19675, NA19680 -> NA19677`), providing real
     `(grandparent [P], aunt/uncle [D], grandchild [S])` and
     `(grandparent [P], parent [D], grandchild [S])` triples where meiotic
     recombination in the intermediate parent creates genuine **drop-out**
     inheritance boundaries (`AB/AC/AD -> AB/AC/EF` or `AB/AC/AD -> AB/AC/CE`).
   - One half-sibling / 3-generation lineage (`NA19238 -> NA19240` and
     `NA19238 -> NA18913 -> NA18914`), never used in Studies 38–39.
   - All 597 distinct parent-child trios as opposite-copy parental controls
     (one randomly chosen window per length and pair, child in `P`, parents in
     `D, S`).
3. **Independent medieval Västerhus family (`chr14` and `chr22`, non-1000G):**
   Archived GLIMPSE2-phased calls (`anc5_ch14.h5`, `anc5_ch22.h5`, phased
   *without* pedigree information) plus direct observed ancient single-allele
   calls for daughter `wes056.SG` from `AADR v66.p1`, reusing the Study 13 /
   Study 38 provenance checks. Because GLIMPSE2 phased these genomes without
   pedigree constraints, they contain real phasing imperfections rather than
   pedigree-assisted phase. Because parental genotypes and labels also rely on
   imputation, Västerhus is evaluated as a separate, clearly caveated
   independent family check.
4. **External segment caller (`ancIBD`):**
   Run `ancIBD` (`hapBLOCK_chrom`) on the 1000 Genomes `chr20` family pairs
   (projected onto the public 1240k Phase 3 map, both with natural phase and
   with controlled phase switches) to benchmark external pairwise IBD segment
   and breakpoint recovery against the factored multi-person model.
5. **Six historical Tàrrega challenges (`targets.tsv`, `runs.tsv`):**
   Exact frozen GRCh37 targets and library runs from Study 39 (`L1`, `L2a`,
   `L2b`, `L2c`, `L3`, `L4`), preserving `primary`, `scored`, and `interior`
   spans separately. Read strictly public fields (`chrom`, `bp37`, `af_eur`,
   `is_tv`) via CLI paths; record SHA-256 checksums for all inputs in
   `outputs/inputs.tsv`. Revisit **only after calibration is frozen**, with no
   assumed ground truth and no discovery classification.

---

## 3. Factored two-process statistical model

### 3.1 Observation layouts and site likelihoods

Support observation layouts $L \in \{\text{P}, \text{D}, \text{S}\}^n$:

- **Primary 1:1 Study 39 comparison layouts:** `PDS`, `PSS`, `PDDS` (one phased
  participant `P` in column 0, $\phi \in \{0, 1\}$).
- **Multi-phased layout:** `PPS` (two phased participants `P0, P1` and one
  sparse participant `S`, $\phi = (\phi_0, \phi_1) \in \{0, 1\}^2$). On `PPS`,
  unchanged Study 39 runs by collapsing column 1 to unphased `D` (`PDS`), and
  the unphased control collapses both phased columns (`DDS`).

Reuse Study 38/39's exact single-site likelihood engine: canonical unordered
chromosome-copy assignments $\mathcal{Z}_n$ ($|\mathcal{Z}_3| = 16$,
$|\mathcal{Z}_4| = 139$), augmented with copy-continuous reversed opposite-copy
bridge orientations in $\mathcal{N}$ (so a single-participant crossover in any
partner is represented under constant phase $\phi$ without forcing a spurious
coincident phase switch: $|\mathcal{Z}_3^{\text{phys}}| = 18$ for `PDS`/`PSS`,
$20$ for `PPS`; $|\mathcal{Z}_4^{\text{phys}}| = 190$ for `PDDS`), 1% symmetric
per-allele error channel, and 99-point allele-frequency grid (`0.01..0.99`). Partition $\mathcal{Z}_n^{\text{phys}}$ into:

- Common-copy states $\mathcal{C}$ (at least one founder copy carried by all
  $n$ participants), further split into phase-orientable common states
  $\mathcal{C}_{\mathrm{or}}$ (at least one phased participant has asymmetric
  carrier sets across its two copies) and phase-symmetric common states
  $\mathcal{C}_{\mathrm{sym}}$ (e.g., all-$n$ IBD2 `AB/AB/AB`).
- Noncommon states $\mathcal{N} = \mathcal{Z}_n \setminus \mathcal{C}$
  (complete independence `null`, subgroup dropping $\ge 1$ person,
  opposite-copy bridges, cycles/overlapping subgroups).

For each substitution class $c \in \{\mathrm{ts}, \mathrm{tv}\}$, bin
$t \in \{0, \dots, B-1\}$, inheritance state $z \in \mathcal{Z}_n$, and phase
orientation $\phi \in \Phi$, accumulate the log-likelihood ratio relative to
`null`:
$$E[c, t, z, \phi] = \sum_{m \in \mathrm{bin}(c, t)} \log \frac{P(y_m \mid z, \phi, f_m)}{P(y_m \mid \mathrm{null}, f_m)}.$$
Condition on complete observations at eligible inference markers. Require at
least 16 `ts` and 16 `tv` markers and at least 2 markers per class in each
half of the interval; record ineligible windows and keep them in all
denominators.

### 3.2 Five competing hypotheses and identifiability guard

Let $\phi' = \mathrm{flip}_p(\phi)$ denote flipping the observed haplotype
order of a single phased participant $p$. Compare five structured explanations:

| Hypothesis | Inheritance boundary ($z$) | Phase switch ($\phi$) | State path structure |
|---|---|---|---|
| `continuous` ($M_0$) | No | No | Constant $z \in \mathcal{C}$, constant $\phi \in \Phi$. |
| `phase_error` ($M_1$) | No | Yes (1 cut $s$) | Constant $z \in \mathcal{C}_{\mathrm{or}}$, single flip $\phi \to \mathrm{flip}_p(\phi)$ at $s \in \{1,\dots,B-1\}$ where $z$ is asymmetric in $p$. |
| `genuine_boundary` ($M_2$) | Yes (1 cut $b$) | No | Constant $\phi \in \Phi$, single transition at $b \in \{1,\dots,B-1\}$ between $\mathcal{C}$ and $\mathcal{N}$ (`left`: $z_L \in \mathcal{C}, z_R \in \mathcal{N}$; `right`: $z_L \in \mathcal{N}, z_R \in \mathcal{C}$). |
| `combined` ($M_3$) | Yes (1 cut $b$) | Yes (1 cut $s$) | Single $\mathcal{C} \leftrightarrow \mathcal{N}$ transition at $b$ AND single identifiable phase flip $\phi \to \mathrm{flip}_p(\phi)$ at $s$ (allowing $s < b$, $s = b$, and $b < s$). |
| `background_subgroup` ($M_4$) | Variable (0 or 1 in $\mathcal{N}$) | Variable (0 or 1) | Constant $z \in \mathcal{N}$ (0 or 1 identifiable flip), OR 1 noncommon-to-noncommon transition $z_L, z_R \in \mathcal{N}$ (0 or 1 identifiable flip). |

**Algebraic identifiability guard:** Whenever participant $p$'s two copies have
identical carrier sets in inheritance state $z$ (`rev_p[z] == z`, e.g., `null`
or `drop0`), $E[c, t, z, \phi] \equiv E[c, t, z, \mathrm{flip}_p(\phi)]$
identically at every marker. A phase switch occurring inside (or solely
affecting) a $p$-symmetric region has zero observational signature and cannot
distinguish `combined` from `genuine_boundary`. Accordingly:

- In `combined` on a `left` boundary ($z_L \in \mathcal{C}, z_R \in \mathcal{N}$):
  $s < b$ requires $z_L$ to be $p$-asymmetric; $s \ge b$ requires $z_R$ to be
  $p$-asymmetric (symmetrically for `right` boundaries).
- The same rule applies to phase switches inside `background_subgroup`.

We explicitly analyze four fundamental identifiability regimes analytically and
in simulation: (i) $P_0$ leaves sharing (`drop_P` or `partial_bg`) with
$s \ge b$ (strictly unidentifiable); (ii) `drop_last` ($P_0$ retains another
partner) at $s = b$ (both events remain identifiable, but ordering $s < b$ vs.
$b < s$ is unidentifiable); (iii) `opposite_copy` boundary in a sibling pair at
$s = b$ (algebraically identical to a boundary in the *other* sibling with no
phase error); and (iv) true germline recombination in $P_0$ shared by all
descendants vs. a phase switch in $P_0$ (algebraically identical under
single-locus haplotype exchange).

### 3.3 Four inference algorithms compared on the identical tensor $E$

1. **`sumprod` (Primary — Exact Cutpoint-Marginalized Factored DP / Constrained FHMM):**
   Computes exact marginal log-likelihoods $\log P(Y \mid M_k; \tau)$ for all
   five hypotheses in **$O(B \cdot S)$** time using `logaddexp.accumulate`
   (factorizing $(z_L, \phi)$ and $z_R$ across $b$, and marginalizing $s$ via
   running log-sum-exp prefixes and suffixes). Uses a single scalar composite-
   likelihood LD inverse-temperature $\tau \in (0, 1]$ calibrated strictly on
   `TRAIN` so log-likelihood ratios account for marker linkage disequilibrium
   and produce calibrated posterior probabilities $P(M_k \mid Y)$ and 90%
   credible intervals for $b$ and $s$. Because cutpoints are integrated with
   uniform prior $1/(B-1)$, marginal scores do not suffer fine-grid
   look-elsewhere inflation. Also computes exact per-bin sharing posteriors
   $P(z_t \in \mathcal{C} \mid Y)$ and exact per-bin phase orientation
   posteriors $P(\phi_t \mid Y, z_t \in \mathcal{C})$ for soft withheld-allele
   reconstruction.
2. **`viterbi_dp` (Exact Penalized Max-Score DP):**
   Computes exact penalized maxima $\max (\tau \cdot \mathrm{loglik} - \lambda_z c_z - \lambda_\phi c_\phi)$
   over the exact same five hypothesis spaces in **$O(B \cdot S)$** using
   `maximum.accumulate`. Direct two-process, fine-grid generalization of Study
   39's penalized maximization.
3. **`fhmm` (Full Unconstrained Factorial HMM, Forward-Backward):**
   Models $(z_t, \phi_t)$ as two independent continuous-time Markov chains with
   per-cM transition rates $(\rho_z, \rho_\phi)$ and rank-2 block-uniform
   inheritance jump matrix ($\mathcal{C} \leftrightarrow \mathcal{N}$ and
   within-block), allowing $0, 1, 2, \dots$ arbitrary boundaries and phase
   switches. Exploits the rank-2 structure so exact forward-backward runs in
   **$O(B \cdot S)$** per interval. Event probabilities for 0 vs. $\ge 1$
   boundary and 0 vs. $\ge 1$ phase switch are obtained exactly via four
   constrained forward passes (blocking inheritance jumps, blocking phase
   switches, blocking both, and full unconstrained), yielding exact inclusion-
   exclusion posteriors for the 4 sharing event combinations alongside
   `background_subgroup` (blocking $\mathcal{C}$).
4. **`enum` (Explicit Cutpoint-Pair Enumeration):**
   Explicit $O(B^2 \cdot S)$ enumeration over all $(b, s)$ pairs, used both to
   verify exact numerical agreement (`< 1e-10`) with `sumprod` and `viterbi_dp`
   and to benchmark runtime scaling across $B \in \{8, 20, 40, 80, 160\}$.

All four are compared head-to-head against the **unchanged Study 39 model**
(`s39_phase`, `s39_fixed`, `s39_unordered`, directly importing
`39_phased_copy/model.py` on its 8-bin grid).

### 3.4 Explicit unresolved outcome and dual-class robustness

- **Whole-interval sharing discovery (1:1 comparison with Study 39):**
  Define the full-interval log-odds margin for `sumprod` (and analogously for
  `viterbi_dp` and `fhmm`) separately on `ts` and `tv` as:
  $$\Delta_{\text{full}}(c) = \log\big(\text{evidence for } M_0 \cup M_1\big) - \log\big(\text{evidence for } M_2 \cup M_3 \cup M_4\big),$$
  taking the weaker class $\min(\Delta_{\text{full}}(\text{ts}), \Delta_{\text{full}}(\text{tv}))$.
  A call requires exceeding the frozen calibration cutoff for that
  `(length, layout, method)`.
- **Five-class event classification with explicit `unresolved`:**
  Compute pooled posterior probabilities $P(M_k \mid Y_{\text{all}})$ and
  separate substitution-class posteriors $P(M_k \mid Y_{\text{ts}})$ and
  $P(M_k \mid Y_{\text{tv}})$. Assign the MAP class $\hat{M} = \arg\max_k P(M_k \mid Y_{\text{all}})$
  only when: (a) the window is eligible, (b) $P(\hat{M} \mid Y_{\text{all}}) \ge \theta_{\text{conf}}$,
  and (c) the weaker substitution class does not strongly contradict $\hat{M}$
  (i.e., $P(\hat{M} \mid Y_{\text{tv}}) \ge \theta_{\text{tv}}$ and $P(\hat{M} \mid Y_{\text{ts}}) \ge \theta_{\text{tv}}$,
  with $(\theta_{\text{conf}}, \theta_{\text{tv}})$ calibrated and frozen on
  `TRAIN`, plus full risk–coverage sweeps reported without cherry-picking).
  Otherwise output **`unresolved`**, always preserving the full five-class
  posterior vector and runner-up hypothesis.

---

## 4. Simulation design, calibration freeze, and evaluation criteria

### 4.1 Core simulation suite (`SEED = 40020`)

On `chr20`, draw intact haplotypes from distinct population donors without
replacement within each trial (60 replicates per population, length `{5, 10}`,
layout `{PDS, PSS, PDDS, PPS}`, and scenario). Cover all five truth classes
with rich sub-scenarios:

1. **`continuous`** (no boundary, no phase switch): `common` (`AB/AC/AD` or
   `AB/AC/AD/AE`) and `extra` (`AB/AC/AC` or `AB/AC/AD/AD`, additional shared
   secondary copy).
2. **`phase_error`** (no boundary, phase switch in `P0` at $s \sim U[0.25, 0.75]$):
   paired perturbations of `common` and `extra`.
3. **`genuine_boundary`** (boundary at $b \sim U[0.25, 0.75]$, alternating left/right
   shared side, no phase switch):
   - `partial_drop`: last participant drops out (`AB/AC/AD <-> AB/AC/EF`)
   - `partial_opposite`: last participant switches to `P0`'s opposite copy
     (`AB/AC/AD <-> AB/AC/BD`)
   - `partial_drop_p`: phased participant `P0` drops out (`AB/AC/AD <-> EF/AC/AD`)
   - `partial_bg`: all sharing ends (`AB/AC/AD <-> AB/CD/EF`)
4. **`combined`** (both boundary $b$ and phase switch $s$):
   - Random-position main benchmark: $(b, s) \sim U[0.25, 0.75]^2$ paired with
     all four boundary types (`partial_drop`, `partial_opposite`,
     `partial_drop_p`, `partial_bg`).
   - **Stratified separation sweep (on `TEST`):** fixed-separation grid
     $\Delta = s - b \in \{0.0, \pm 0.25, \pm 0.5, \pm 1.0, \pm 2.0\}\text{ cM}$
     (plus $\pm 4.0\text{ cM}$ at `10 cM`), anchored around the interval center
     with jitter $\pm 0.25\text{ cM}$ so positions do not align artificially to
     grid lines, across `partial_drop`, `partial_opposite`, and `partial_drop_p`,
     testing both event orderings ($s < b$, $s = b$, $b < s$).
   - **Multi-event FHMM stress:** two phase switches in a `continuous` interval,
     and an internal shared core (two boundaries) — testing where `fhmm`
     differs from single-event `sumprod`.
5. **`background_subgroup`** (both without and with a phase switch in `P0`):
   - `background` (`AB/CD/EF` or `AB/CD/EF/GH`),
   - `drop0`, `drop1`, `drop2` (and `drop3` for `n=4`),
   - `bridge0`, `bridge1`, `bridge2` (and `bridge3`, opposite-copy sharing),
   - `cycle` (overlapping subgroups: triangle `AB/AC/BC` or 5-pair `AB/AC/BC/AD`),
   - `partner` (subgroup partner switch `AB/AC/DE <-> AB/DE/AC`).

### 4.2 Sensitivity and stress suite (held-out `TEST` populations)

Evaluate paired perturbations on the same underlying held-out founders across
six axes:

- **Ordinary:** `S` availability `0.80`, error `0.01`, local pop frequencies, `0.01 cM` thinning.
- **Coverage stress:** `S` availability `0.55` and `0.30`.
- **Error stress:** per-allele genotyping error `0.02` and `0.05`.
- **Reference mismatch:** `shifted` (50% local + 50% pooled `TRAIN`) and
  `distant` (100% pooled `TRAIN`).
- **Marker density stress:** `0.05 cM` thinning (~5x sparser) and `0.10 cM`
  thinning (~10x sparser).
- **Combined stress:** `0.55` coverage + `0.02` error + `shifted` reference
  (exact Study 39 combined stressor), plus `severe` (`0.55` coverage + `0.02`
  error + `shifted` reference + `0.05 cM` density).

### 4.3 Calibration freeze (`TRAIN` = `JPT, TSI` only)

Before scoring any `TEST`, empirical, or historical dataset:

1. Select scalar LD temperature $\hat{\tau} \in \{0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.75, 1.0\}$
   by minimizing out-of-population (`JPT` $\leftrightarrow$ `TSI`) 5-class
   negative log-likelihood on calibration trials (evaluated separately per
   layout family or globally, freezing one transparent value per layout).
2. Select `viterbi_dp` penalties $(\lambda_z, \lambda_\phi)$ and `fhmm` rates
   $(\rho_z, \rho_\phi)$ on `TRAIN` to maximize calibration macro-F1 without
   violating the 5% whole-interval FDF cap.
3. For whole-interval discovery, freeze per-`(length, layout, method)` cutoffs
   using Study 39's exact rule: lowest threshold on `[-5, 30]` by `0.5`
   (`0..30` by `0.5` for unchanged `s39_*` baselines) achieving at least 20
   calls and $(\text{wrong} + 1)/(\text{calls} + 1) \le 0.05$ on `TRAIN`;
   otherwise abstain.
4. Freeze the 5-class unresolved thresholds $(\theta_{\text{conf}}, \theta_{\text{tv}})$
   on `TRAIN` targeting at least 90% accuracy among resolved calls while
   retaining at least 50% resolved coverage on `TRAIN`.
5. Record all frozen parameters and their SHA-256 digest in `CALIBRATION.md`
   and `outputs/calibration_params.tsv` before running `TEST`.

### 4.4 Pre-registered evaluation metrics and decision criteria

Report all metrics with Wilson 95% confidence intervals (for proportions) or
paired normal CIs (for differences), conditional on finite donor pools:

- **Event classification:** 5-class + `unresolved` confusion matrices, accuracy
  (overall and resolved), unresolved rate, macro-F1, and explicit
  boundary-vs-phase confusion rates.
- **Whole-interval discovery & FDF:** recall on full-interval sharing
  (`continuous` + `phase_error`), false discovery fraction, and proportion of
  false calls caused by partial-sharing extension, compared directly against
  unchanged Study 39 (`s39_phase`, `s39_unordered`).
- **Localization:** boundary error and phase-switch error within `0.5 cM` and
  `0.25 cM`, MAE/median error (cM), and exact-side + interval Jaccard (`IoU`),
  stratified by event separation $\Delta = s - b$, ordering, and boundary type.
- **Uncertainty calibration:** Expected Calibration Error (ECE, 10 bins),
  multiclass Brier score, log-loss (raw $\tau = 1$ vs. calibrated $\hat{\tau}$),
  and empirical coverage of nominal 90% credible intervals for $b$ and $s$.
- **Withheld-allele reconstruction:** on bucket-2 heterozygous sites in `P0`,
  transmitted-allele accuracy (overall and transversions) inside true shared
  regions across `continuous`, `phase_error`, `genuine_boundary`, and
  `combined`—comparing Study 39 hard orientation, factored MAP orientation, and
  posterior-weighted orientation—plus hidden-`P` Brier score and 90%-confidence
  accuracy/yield.

**Pre-registered toolkit-advancement bar (deliberately stringent):**
To recommend immediate toolkit integration into Genetic Kinship, the primary
factored model (`sumprod`) would need to satisfy ALL four criteria across all
primary layouts (`PDS`, `PSS`, `PDDS`) and lengths (`5`, `10` cM) on held-out
ordinary + phase-switched evaluation trials:
1. Whole-interval FDF $\le 5\%$ without losing more than 2 percentage points of
   recall relative to unchanged Study 39 `phase`, while cutting partial-sharing
   extension false discoveries by at least half;
2. Boundary localization within `0.5 cM` on `combined` (`partial_drop`) trials
   improving by at least 15 percentage points over unchanged Study 39 `phase`;
3. Calibrated 5-class posterior ECE $\le 0.05$ with $\ge 85\%$ accuracy on
   resolved calls; and
4. Empirical family replication showing lower boundary-vs-phase confusion than
   unchanged Study 39 without degrading withheld-allele reconstruction.

Meeting a subset of these criteria (or identifying structural identifiability
limits under stress/coincidence) directs whether the capability should advance
to a narrow diagnostic/prototype, remain experimental, or be deferred.

---

## 5. Historical Tàrrega challenges (post-calibration only)

After calibration is frozen, apply the exact same factored models (`sumprod`,
`viterbi_dp`, `fhmm`) alongside unchanged Study 39 to the six public Tàrrega
challenges in `39_phased_copy/targets.tsv` (`L1`, `L2a`, `L2b`, `L2c`, `L3`,
`L4`). Preserve `primary`, `scored`, and `interior` intervals separately.
Report five-class posterior distributions, `ts` and `tv` margins, inferred
boundary/switch locations with 90% credible intervals, and leave-one-out
exclusions across all nine combinations of library (`merged`, `shotgun`,
`capture`) and reference (`EUR`, `local`, `pooled`). Treat all six challenges
strictly as unresolved empirical diagnostics with no assumed ground truth and
no discovery classification.
