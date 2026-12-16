# Missing covariates — binary outcome

The `missing/continuous` design with a binary outcome on the risk-difference
scale. See `missing/ADEMP.md` for the DGM, mechanisms and handling methods.

| | |
|---|---|
| array | **191,500 jobs**, `bin_miss_1.sh` … `bin_miss_22.sh`, one block of the grid each (`missing/ADEMP.md`, "Design"); each script's header gives its rows |
| results | `../results/missing/binary/scenario_<k>/<n>/<type>/<prop>/<mechanism>/<method>/` |
| figures | `../miss_results.R` / `.qmd` (`outcome = binary`) — every metric, to `results/all_figures/`; the diagnostic counterpart to the chapter script `results_processing/thesis_figures/miss_bin.R` |

## The DGM

The `binary_missing` table is built from the continuous scenarios in
`R/dgm_scenarios.R`.

- **The effect is on the risk-difference scale.** `P(Y = 1) = m0(x) + W·τ(x)`,
  with the control risk `m0 = 0.40 + 0.20·plogis(−0.5·X1 + X2)` bounded in
  [0.40, 0.60] (mean 0.49). The modifiers are the continuous ones
  sign-reversed and scaled by `RD_SCALE_MISS`, with X4 and X5 through `tanh`.
  X1 and X2 are purely prognostic, and only **weakly** so: m0's SD is 0.039.
- **`bW`** is set so that the true ATE is the same marginal RD in all
  scenarios. At n = 500 it is −0.124, −0.124, −0.049, 0.011 and 0.102 for
  scenarios 1–5; the true RD is −0.124 and the power 0.80.
- **MNAR-tau.** U enters the treatment effect as `bU·tanh(U)`, with bU = 0.12
  and U ~ N(0, 2²). That term is bounded, so every treated risk stays inside
  [0.01, 0.99]; `RD_SCALE_MISS` allows for it. It has mean zero, so it leaves
  the RD and the power as they are, and the U-free truth *is* the average over
  U. It is calibrated without U, as in `missing/continuous`, so every mechanism
  shares one `bW` and one truth per scenario.
- **MNAR-Y0.** The same `bU·tanh(U)` added to the control risk instead, so in
  both arms: an SD of 0.096, about 2.4 times m0's own. The control risk stays
  in [0.28, 0.72] and the treated risk has exactly MNAR-tau's bound.

`dr_oracle`'s outcome model returns the true outcome mean, so it is an exact
oracle under every mechanism.

### HTE scale

`RD_SCALE_MISS[k]` is the largest scale, to 3 dp, that keeps every treated risk
inside [0.01, 0.99] under MAR at n = 100–1000 and under MNAR at n = 250–1000:
0.096, 0.057, 0.222, 0.161 for scenarios 2–5. `bU = 0.12` (`BU_MISS`) is kept
fixed; `sU = 2` pushes `tanh(U)` towards ±1, and the amputation standardises U,
so this strengthens the selection without touching the bounds.
`R/bin_verify_hte.R` re-derives the scales (its check 6).

The mechanisms' strength, from `missing/miss_dgm_checks.R` (scenario 2,
n = 20,000):

| | binary | `missing/continuous` |
|---|---|---|
| U's share of Var(Y) | 4% | 45% |
| AUC of incompleteness from Y, MNAR-Y0 | 0.53 | 0.66 |
| E[U-term \| complete] | −0.02 | −0.25 |
| CC ATE bias under MNAR-tau, % of the ATE | −24% | −89% |

Still far weaker than the continuous mechanisms: a Bernoulli outcome's own
variance dominates, and the bounds cap bU. Read the binary MNAR results as a
mild version of the continuous ones, and binary MNAR-Y0 as nearly MCAR.

`Rscript R/calibration_report.R` prints `bW`, the RD and the power, with the
MNAR treated-risk floor and ceiling (shared by MNAR-Y0 and MNAR-tau).

## True-CATE HTE test evaluation

`bin_miss_metrics.R` also writes `bin_miss_true_cate_tests.RDS` — the BLP and
independence tests run on the true CATE and true nuisances (`truth$tau`,
`truth$p0`, `W.hat = 0.5`) instead of an estimator's fitted ones, one
`BLP_p`/`BLP_p_os`/`indep_cate` row per (scenario, n, type, prop, mechanism, method,
run). See `missing/ADEMP.md`, "Heterogeneity tests". Every scenario-1 test is
`NA` (constant true CATE), and so are `method == "multiple_imputation"` rows (no
single covariate matrix is saved).

`bin_miss_metrics.R` scores one parameter combination at a time and also writes
`bin_miss_ci_metrics.RDS` (interval metrics, runs 1–100).

## Running it

```bash
qsub missing/binary/jobscripts/bin_miss_1.sh        # ... through bin_miss_22.sh
Rscript study.R check missing/binary/bin_miss_config.R
qsub missing/binary/jobscripts/bin_miss_metrics.sh
```

Every model's HTE tests are written by the simulation itself
(`PROFILES$missing`), and the MI arm saves its per-imputation tests
(`mi_tests`, see `missing/ADEMP.md`). Bands, MI pooling and the adaptive
`sample.fraction` run on runs 1–100 only.

Then, for the figures:

```bash
Rscript missing/miss_results.R binary              # every metric, to results/all_figures/
quarto render missing/miss_results.qmd -P outcome:binary --output bin_miss_results.html
```
