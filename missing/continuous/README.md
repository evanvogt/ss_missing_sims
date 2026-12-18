# Missing covariates — continuous outcome

The main missing-data design. See `missing/ADEMP.md` for the mechanisms and
handling methods.

| | |
|---|---|
| array | **150,500 jobs**, `cts_miss_1.sh` … `cts_miss_18.sh`, one block of the grid each (`missing/ADEMP.md`, "Design"); each script's header gives its rows |
| results | `../results/missing/continuous/scenario_<k>/<n>/<type>/<prop>/<mechanism>/<method>/` |
| metrics | `cts_miss_metrics.RDS` (point metrics, fitted units and test sample, with `rel_efficiency` against the `complete_data` arm); `cts_miss_ci_metrics.RDS` (interval metrics); `cts_miss_true_cate_tests.RDS` (true-CATE HTE tests) |

## Calibration

The `continuous_missing` table has baseline `b0 = 0.4`, `b1 = −0.5`, `b2 = 1`,
and `bW` is calibrated per n (`calibrate_bW()`): every trial is planned for 80%
power under homogeneity. With correlated covariates the planned SD carries Cov(X1, X2), which moves the
planned effect to −0.27, and scenario 3's `bW` moves further because
E[X4·X5] = 0.5. The MNAR `U` term is heterogeneity the plan knows nothing
about, like the rest, so it is left out of the calibration too; that keeps one
`bW` and one truth per scenario across every mechanism. At n = 500, from
`Rscript R/calibration_report.R`:

| scenario | `bW` | realised power | MNAR-Y0 | MNAR-tau |
|---|---|---|---|---|
| 1 | −0.27 | 0.81 | 0.54 | — |
| 2 | −0.27 | 0.66 | 0.46 | 0.54 |
| 3 | −1.42 | 0.56 | 0.41 | 0.47 |
| 4 | −0.87 | 0.76 | 0.51 | 0.61 |
| 5 | −1.67 | 0.68 | 0.47 | 0.56 |

MNAR-Y0's `U` (`bU = 1`, as prognostic as X2) adds variance 1 to *both* arms,
the plan knows nothing about it, and so it costs the most power.

## Files

| file | role |
|---|---|
| `cts_miss_config.R` | the grid — **the** definition, never filtered |
| `cts_miss_dgms.R` | names the `continuous_missing` scenario set + the missingness machinery |
| `cts_miss_models.R` | `family = gaussian()`, `profile = "missing"`, `ipw`, `ci`, `Z_query`, `Z_test` threaded through |
| `cts_miss_analysis.R` | array entry point |
| `cts_miss_metrics.R` | scores one parameter combination at a time, so the study is never all in memory |
| `../miss_results.R` / `.qmd` | shared with `binary/`: every metric, to `results/all_figures/` — the diagnostic counterpart to the chapter script `results_processing/thesis_figures/miss_cts.R` |

`ipw` becomes grf `sample.weights` (bootstrap refits included) and SuperLearner
`obsWeights`. `ipw = NULL` reproduces the unweighted path exactly.

## Gotchas

**Bands, MI pooling and the adaptive `sample.fraction` run on runs 1–100 only**
(`CI_RUNS` in `cts_miss_config.R`); runs 101–500 are point estimates. The
per-unit bootstrap draws are not saved.

**`multiple_imputation` fits 50 imputed datasets and saves one result.** The
analysis script fits each and Rubin-combines with `combine_mi()` (and
`combine_mi_ci()` for the bands); only `causal_forest`, `dr_random_forest` and
`dr_semi_oracle` are combined. Each arm keeps each imputation's CATE estimates
(`tau_mi`, n × 50), the Rubin variance's two components (`variance_within`,
`variance_between`) and `mi_tests`, the 50 imputations' HTE tests, unpooled: the
pooling rule is still to be decided (`missing/ADEMP.md`, "Pooling the
`multiple_imputation` arm's HTE tests"), so the arm's `BLP_p`/`indep_*` metrics
stay `NA` until it is. The imputed datasets are not saved, only Y and W.

**The row-dropping methods drop rows from the truth too.** `complete_cases` and
`IPW` return `retained_indices`, and `generate_and_process_data()` subsets
`truth` to match — otherwise estimates and truth would be misaligned.

**`cts_miss_true_cate_tests.RDS` runs the BLP and independence tests on the
true CATE and true nuisances instead of an estimator's** (`truth$tau`,
`truth$p0`, `W.hat = 0.5` — `missing/ADEMP.md`, "Heterogeneity tests"), one row
per (scenario, n, type, prop, mechanism, method, run), no per-model dimension.
Every scenario-1 true-CATE test is `NA`: the true CATE is constant there.
`method == "multiple_imputation"` rows are `NA`: no single covariate matrix is
saved to test against.

**Every model carries the HTE tests**, `dr_random_forest` included
(`PROFILES$missing` sets `dr_rf_tests = TRUE` in `R/cate_models.R`).

## Running it

```bash
qsub missing/continuous/jobscripts/cts_miss_1.sh       # ... through cts_miss_18.sh
Rscript study.R check missing/continuous/cts_miss_config.R
qsub missing/continuous/jobscripts/cts_miss_metrics.sh
```

Then, for the figures:

```bash
Rscript missing/miss_results.R continuous         # every metric, to results/all_figures/
quarto render missing/miss_results.qmd -P outcome:continuous --output cts_miss_results.html
```

To run only some methods, take e.g. `grid_indices(study, method = "complete_data")`
or `grid_indices(study, method = c("IPW", "regression"))`
and submit those — do **not** filter the grid.
