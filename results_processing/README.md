# Results processing

Figures and summaries built from the `*_metrics.RDS` files each study produces.
Nothing here reads per-run simulation output directly — run the study's
`*_metrics.R` first.

## Layout

| | |
|---|---|
| `thesis_figures/` | the figures that go in the thesis, one script per chapter section |
| `thesis_tables/` | the LaTeX tables that go in the thesis |

Each script reads `../results/<study>/..._metrics.RDS` (for example
`../results/missing/continuous/cts_miss_metrics.RDS`) and writes under
`../results/thesis_figures/` or `../results/thesis_tables/`. Run a script from
its own folder: `cd results_processing/thesis_figures && Rscript missing.R`.

The scripts filter to n = 500. The n axis (`complete_data` at 100–1000, every
method at 250–1000), the test-sample columns (`*_test`) and
`*_miss_ci_metrics.RDS` (interval metrics) have no figures or tables yet.

## `thesis_figures/`

| script | reads |
|---|---|
| `missing.R` | the continuous missing-data study (main chapter), scenarios 1–4, DR-RandomForest only: bias difference and relative efficiency against the complete-data arm, as separate figures, handling method on x, complete vs incomplete units by colour |
| `miss_cts.R`, `miss_bin.R` | the missing-data studies on the pre-2026-09-29 metrics (all-unit bias/MSE). `missing.R` supersedes `miss_cts.R` for the continuous study; `miss_bin.R` has no equivalent yet |

Shared presentation lives in `R/figures.R`: the display labels
(`MODEL_LABELS`, `METHOD_LABELS`, `MECHANISM_LABELS`), the palette and theme,
`summarise_metrics()` for mean ± Monte Carlo SE, `save_fig()` for the standard
21×15cm size, and the plot shapes both pairs of scripts use
(`point_range_plot`, `distribution_plot`, `make_bm_plots`), so renaming an
estimator is a one-line change.

Each script still owns its paths, its filters and its choice of panels — the
shared module handles presentation, not analysis.

## `thesis_tables/`

Booktabs `longtable`s, written to `../results/thesis_tables/`: one table per
estimator (DR-RF, CF, DR-SL) and per test, per outcome:

| script | writes | rows × columns |
|---|---|---|
| `miss_tables.R` | `{cts,bin}_miss_<model>.tex`, `{cts,bin}_miss_tests_<test>.tex` | scenario / method × mechanism × (relative efficiency, CATE bias difference) × (complete, incomplete units), for DR-RF, CF and DR-SL only; tests (one-sided BLP, PO independence): scenario / method × mechanism × model, with a True CATE column. Means and rates alone, MCSE in the caption |

The appendix tables give the mean alone and put the largest MCSE of each metric
in the caption (`mcse_note()`, `binom_mcse_note()`). Summaries come from the
figures' `summarise_metrics()`; the layout helpers (`wide_table()` for the
compact tables) are in `R/tables.R`. `miss_tables.R` takes optional
`[results root] [table dir]` arguments for a smoke run. Run from
`results_processing/thesis_tables/`:

```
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
