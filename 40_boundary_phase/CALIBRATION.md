# Freeze before held-out test, empirical, and historical scoring

All Study 40 hyperparameters and operating thresholds were fit strictly on the
25,440 calibration trials from `JPT` and `TSI` on chromosome 20 (`3,120` per
length for `PDS`, `PSS`, `PPS`; `3,360` per length for `PDDS`, each containing
`480` full-interval positives: `240` `continuous` + `240` `phase_error`). No
held-out test population (`CDX`, `FIN`, `STU`, `ACB`), empirical family, or
historical Tàrrega locus was inspected before freezing these files.

## Frozen digests

- [outputs/calibration_params.tsv](outputs/calibration_params.tsv):
  `SHA-256: e2676764915386472ef1377723522659b7c04f17e799919d46f618e584746c05`
- [outputs/cutoffs.tsv](outputs/cutoffs.tsv):
  `SHA-256: 84035d737f029d5a20dd7369b5af0b7234be345b32370820d491685d9a48ad23`

## Frozen per-layout hyperparameters

| Layout | LD temperature $\hat{\tau}$ | DP penalty ($\lambda_b = \lambda_s$) | FHMM rate ($\rho_z = \rho_\phi$, /cM) | Unresolved cutoffs ($\theta_{\text{conf}}, \theta_{\text{tv}}$) | Calibration resolved coverage | Calibration resolved accuracy |
|---|---:|---:|---:|---|---:|---:|
| `PDS` | `0.5` | `4.0` | `0.04` | `(0.55, 0.05)` | `96.4%` | `93.4%` |
| `PSS` | `0.6` | `4.5` | `0.08` | `(0.55, 0.05)` | `91.4%` | `91.2%` |
| `PDDS` | `0.5` | `5.0` | `0.04` | `(0.55, 0.05)` | `97.1%` | `93.6%` |
| `PPS` | `0.5` | `4.0` | `0.04` | `(0.55, 0.05)` | `97.6%` | `93.1%` |

Across all four layouts, composite-likelihood LD tempering ($\hat{\tau} \in \{0.5, 0.6\}$)
reduced balanced 5-class calibration negative log-likelihood by 25–48% relative
to uncalibrated $\tau = 1.0$ (`0.4031 -> 0.2331` on `PDS`, `0.4920 -> 0.3671`
on `PSS`, `0.4785 -> 0.2478` on `PDDS`, `0.4144 -> 0.2400` on `PPS`; full grid
in [outputs/tau_sweep.tsv](outputs/tau_sweep.tsv)).

All 48 `(length, layout, method)` whole-interval discovery combinations yielded
finite operating cutoffs under the pre-registered rule
`(wrong + 1) / (calls + 1) <= 0.05` with `calls >= 20`. Note that `s39_*`
cutoffs are searched on `[0, 30]` by `0.5` matching Study 39, while factored
log-odds margins (`sumprod`, `viterbi`, `fhmm`) are searched on `[-5, 30]` by
`0.5`. All parameters remain strictly frozen throughout held-out evaluation,
stress testing, empirical family checks, and historical Tàrrega diagnostics.
