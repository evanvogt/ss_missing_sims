# Missing covariates

What happens to CATE estimation when covariates are missing, and which handling
method costs least?

Two studies with one design:

| folder | question |
|---|---|
| `continuous/` | continuous outcome: 8 handling methods + a `complete_data` reference × 3 mechanisms (MAR, MNAR-Y0, MNAR-τ) |
| `binary/` | the same design with a binary outcome, the treatment effect on the risk-difference scale |

The full design — n axis, correlated covariates, mechanisms and their pairing,
the amputation, each handling method, test points, bootstrap bands and their MI
pooling, the adaptive `sample.fraction`, the split scoring on complete and
incomplete units, and the open decision on pooling the MI arm's HTE tests — is
in [`ADEMP.md`](ADEMP.md). Each study folder's README covers its own run
commands and files.

Results saved before 2026-09-26 use older scenario numbers; the map is in
`docs/DEVLOG.md`.

## Running

Each grid is **150,500 jobs**: 500 runs per cell, with bootstrap bands, MI
pooling and the adaptive `sample.fraction` on runs 1–100 only. The grid is split
into 18 array jobs per outcome (`cts_miss_1.sh` … `cts_miss_18.sh`,
`bin_miss_1.sh` … `bin_miss_18.sh`); each script's header gives its rows and
`tests/run_tests.R` checks that the 18 cover the grid exactly once. Every job is
1 cpu, 1 worker, 1 grf thread (pilot: `tests/pilot_miss.R`, `tests/pilot_miss.sh`;
2 cpus cost more cpu-hours in every shape). The arrays are not throttled: the
scheduler holds each user to 500 cpus at once, and RStudio sessions do not count
towards it, so several arrays can be queued together.

```bash
qsub missing/continuous/jobscripts/cts_miss_1.sh       # ... through cts_miss_18.sh
qsub missing/binary/jobscripts/bin_miss_1.sh           # ... through bin_miss_18.sh
```

Then check and metrics as usual (see each study's README). Every model carries
its HTE tests natively (`PROFILES$missing`), and the MI arm saves its
per-imputation tests.

`Rscript missing/miss_dgm_checks.R` (from the repo root) checks the DGM's
claims at n = 20,000 with no simulation output.

## Results files

`miss_results.R` / `miss_results.qmd` (one copy for both outcomes: an
`outcome` argument / Quarto param) show **every** metric a study's
`*_metrics.R` computes — bias, ATE bias, MSE, RMSE, MAE, relative
efficiency, correlation, Spearman, sign accuracy, the three HTE-test p-values,
and the `n_na` diagnostic. Figures go to `results/all_figures/missing/<study>/`.

These are the diagnostic view. `results_processing/thesis_figures/miss_*.R` is
the chapter view: the two or three panels that get printed, written to
`results/thesis_figures/`. The two never overwrite each other.

Labels, palette, the mean ± MCSE summary and the point-range panel are shared
via `R/figures.R` — `MISS_SCENARIO_LABELS`, `METHOD_LABELS`,
`MECHANISM_LABELS`, `STRATEGY_LABELS` and `point_range_plot()` in particular.
Rename an estimator or a handling method there and every figure follows.
