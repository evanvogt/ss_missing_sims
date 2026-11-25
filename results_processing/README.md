# Results processing

Figures and summaries built from the `*_metrics.RDS` files each study produces.
Nothing here reads per-run simulation output directly — run the study's
`*_collect.R` and `*_metrics.R` first.

## Layout

| | |
|---|---|
| `thesis_figures/` | the figures that go in the thesis, one script per chapter section |
| `thesis_tables/` | the LaTeX tables that go in the thesis |

Each script reads `../results/<study>/..._metrics.RDS` (for example
`../results/correlated/continuous/cts_corr_metrics.RDS`) and writes under
`../results/thesis_figures/` or `../results/thesis_tables/`. Run a script from
its own folder: `cd results_processing/thesis_figures && Rscript sample_size.R`.

## `thesis_figures/`

| script | reads |
|---|---|
| `sample_size.R` | the correlated sample-size studies (the chapter): per outcome, scenarios 1–4 and 5–10 (`*_supp_*`), each at ρ = 0.5 and as the paired ρ = 0.5 − ρ = 0 difference (`*_rhodiff_*`): bias/RMSE, and HTE test rejection rates at `HTE_ALPHA` (`R/figures.R`) |
| `ss_ci.R` | the correlated CI studies, `CI_sf` sweep: per outcome, at ρ = 0, ρ = 0.5 and the paired difference, one figure per interval metric (`{cts,bin}_corr_{rho0,rho05,rhodiff}_ci_{marg,simul,len}.png`), scenarios across, n down, `CI_sf` on x; the inbuilt causal-forest interval is a flat line with its MCSE band. Coverage on a fixed y scale, length free per panel. A study with incomplete metrics is skipped. optimal_sf figures to follow |
| `missing.R` | the continuous missing-data study (main chapter), scenarios 1–4, DR-RandomForest only: bias difference and relative efficiency against the complete-data arm, as separate figures, handling method on x, complete vs incomplete units by colour |
| `miss_cts.R`, `miss_bin.R` | the missing-data studies on the pre-2026-09-29 metrics (all-unit bias/MSE). `missing.R` supersedes `miss_cts.R` for the continuous study; `miss_bin.R` has no equivalent yet |
| `miss_cts_ci.R` | MI confidence intervals |

Shared presentation lives in `R/figures.R`: the display labels
(`MODEL_LABELS`, `METHOD_LABELS`, `MECHANISM_LABELS`), the palette and theme,
`summarise_metrics()` for mean ± Monte Carlo SE, `save_fig()` for the standard
21×15cm size, and the plot shapes both pairs of scripts use
(`point_range_plot`, `distribution_plot`, `make_bm_plots`), so renaming an
estimator is a one-line change.

Each script still owns its paths, its filters and its choice of panels — the
shared module handles presentation, not analysis.

## `thesis_tables/`

Booktabs `longtable`s, written to `../results/thesis_tables/`. For the
sample-size studies, one table for scenarios 1–4 (`*_main.tex`) and one for
5–10 (`*_supp.tex`); for the missing-covariate studies, one table per
estimator (DR-RF, CF, DR-SL) and per test, per outcome:

| script | writes | rows × columns |
|---|---|---|
| `ss_tables.R` | `{cts,bin}_corr_{rho05,rhodiff}_ss_{main,supp}.tex` | scenario / model × (bias, MSE, Pearson) × n, means alone; the largest MCSE of each metric is in the caption. No ρ = 0 tables: it is the ρ = 0.5 value minus the difference |
| `ss_test_tables.R` | `corr_{rho05,rhodiff}_ss_tests_{main,supp}.tex` | scenario / test / model × (continuous, binary) × n, rejection rates at `HTE_ALPHA` (or their paired ρ difference) of the one-sided BLP and PO-independence tests, with a True CATE reference row; MCSE in the caption |
| `ss_ci_tables.R` | `{cts,bin}_corr_rho05_ci_compact.tex`, `cts_corr_ci_sf.tex` | correlated CI studies at ρ = 0.5: scenario / n / model × (marginal and simultaneous coverage, mean length) × `CI_sf` 0.05, 0.25, 0.5, means alone, MCSE in the caption; the full grid and ρ = 0 are the figures'. optimal_sf: scenario / n / ρ (0, 0.5, paired Δ) × ratio picked, plug-in and true-τ coverage, length. A study with incomplete metrics is skipped |
| `miss_tables.R` | `{cts,bin}_miss_<model>.tex`, `{cts,bin}_miss_tests_<test>.tex` | scenario / method × mechanism × (relative efficiency, CATE bias difference) × (complete, incomplete units), for DR-RF, CF and DR-SL only; tests (one-sided BLP, PO independence): scenario / method × mechanism × model, with a True CATE column. Means and rates alone, MCSE in the caption |

The sample-size, CI and missing-covariate appendix tables give the mean alone
and put the largest MCSE of each metric in the caption (`mcse_note()`,
`binom_mcse_note()`). Summaries come
from the figures' `summarise_metrics()`; the layout helpers (`wide_table()`
for the compact tables) are in `R/tables.R`. `ss_tables.R`, `ss_test_tables.R`,
`ss_ci_tables.R` and `miss_tables.R` take optional `[results root] [table dir]`
arguments for a smoke run. Run from
`results_processing/thesis_tables/`:

```
Rscript ss_tables.R
Rscript ss_test_tables.R
Rscript ss_ci_tables.R
Rscript miss_tables.R
```

The thesis preamble needs `\usepackage{booktabs, longtable, pdflscape, array}`.
Each script's header explains its metric choices (e.g. one bias column,
relative ATE bias but not relative CATE bias).

## Regenerate after a metrics change

These scripts read `bias` directly with no sign compensation. Bug G flipped the
convention to `est - true`, so **every figure showing bias needs regenerating**,
though none of the scripts needed editing.

`MECHANISM_LABELS` maps both `MNAR`/`MNAR-Y` and the older `AUX`/`AUX-Y`
spellings to the same display label, so figures built from results generated
before the rename still work.

## Gotchas

`ggridges`, `patchwork`, `scales` and `purrr` are loaded by the individual
scripts that use them, not by `R/figures.R` — a shared module should not force
packages on callers that do not need them. If a script fails on a missing
plotting package, that is why.
