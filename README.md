# ss_missing_sims

Simulation studies evaluating CATE (Conditional Average Treatment Effect)
estimation for continuous and binary outcomes when covariates go missing. Split
from [drf_sims](https://github.com/evanvogt/drf_sims) at commit `62b8688`,
keeping only the missing-data studies; the history before that commit is shared
with it. The sample-size studies were folded in: `complete_data` runs at
n = 100–1000 inside `missing/`.

The question throughout: **when the treatment effect varies between people, which
estimators recover that variation, and under what conditions do they stop
working?** Here: as covariates go missing, with point estimates and intervals,
scored on the fitted units and at fixed test points.

## Where each result comes from

Keyed by topic. Every study folder has an `ADEMP.md` with its design and the
reasons for it (aims, data-generating mechanisms, estimands, methods,
performance measures), and a README for running it.

| question | study (code) | what it produces |
|---|---|---|
| What do missing covariates do, and which handling method is best? Do CATE intervals reach nominal coverage, with and without missing data? | `missing/{continuous,binary}/` | figures `results_processing/thesis_figures/{miss_cts,miss_bin,missing}.R`; tables `thesis_tables/miss_tables.R` |

The shared code is in `R/`; the layout section below says what is where.

## Reproducing the results

There are three levels, from cheapest to dearest.

**1. Check the code (a laptop, about 15 seconds).**

```bash
Rscript tests/run_tests.R
```

It checks that the data-generating mechanisms deliver the effects they plan
for, that every study's jobscript ranges match its parameter grid, that the
bootstrap bands have their nominal coverage, and that the metrics have the
conventions the text states. It needs no results.

**2. Rebuild the figures and tables from the metrics files (a laptop).** Each
study's metrics step writes a small `*_metrics.RDS` into its results folder,
and the scripts in `results_processing/` read only those, for example
`../results/missing/continuous/cts_miss_metrics.RDS`. With those in place:

```bash
cd results_processing/thesis_figures && Rscript missing.R
cd ../thesis_tables && Rscript miss_tables.R
```

`results_processing/README.md` lists which script reads which study. The
metrics files are not in this repository (see "Where the results live").

**3. Re-run a study (the HPC cluster).** The simulations are about 301,000
independent array jobs in total (150,500 per outcome), each a few minutes to a
few hours. They were
run on Imperial's PBS cluster and are not meant to be re-run on a laptop. One
run of any study can be tried locally, as a smoke test, by giving the analysis
script a row number of the study's grid:

```bash
cd missing/continuous
Rscript cts_miss_analysis.R 1        # row 1 of the grid; writes to ../results, beside the repository
```

See "Running a study" below for the full cluster sequence (submit, check,
metrics).

### Where the results live

Results are large, so they are written **outside the repository**, next to it:

```
<parent>/ss_missing_sims/  this repository
<parent>/results/        per-run files, <study>/<parameters>/res_sim_<run>.RDS
                         and each study's *_metrics.RDS files
```

Every path comes from the study's `<prefix>_config.R` (`res_path`), built from
`here()`, so the repository can sit anywhere as long as `results/` is its
sibling. <!-- add the location of the deposited *_metrics.RDS files here -->

### Software

The results are produced on Imperial's cluster with R 4.6.1 from the conda
environment `miss-env`, exported to `environment.yml`; the versions of the
packages the code loads are in `sessionInfo_cluster.txt`. See "Dependencies" at
the end.

## Layout

```
R/                    shared library - every study sources from here
├── utils.R           RNG streams, crossfitting fold bookkeeping
├── dgm_scenarios.R   scenario tables + the data generator
├── missingness.R     amputation and missing-data handling
├── cate_models.R     the estimators + cate_methods()
├── bootstrap_ci.R    half-sample bootstrap, MI pooling, sf calibration
├── metrics.R         metric definitions + the metrics pipeline
├── pipeline.R        study configs, collect, check
├── figures.R         display labels, palette, plot helpers
├── bin_verify_hte.R  checks the binary risk-difference scenarios, re-derives RD_SCALE
└── regression_check.R  old-vs-new equivalence harness

missing/              missing covariates (continuous, binary)
results_processing/   thesis figures and tables
tests/                quick invariant checks (Rscript tests/run_tests.R)
docs/                 DEVLOG.md - bug ledger and re-run history
```

Each study folder has the same shape:

| file | |
|---|---|
| `<s>_config.R` | the parameter grid and results path — **the** definition |
| `<s>_dgms.R` | names this study's scenario set |
| `<s>_models.R` | this study's configuration of the shared estimators |
| `<s>_analysis.R` | array entry point; one grid row per index |
| `<s>_metrics.R` | computes metrics |
| `jobscripts/` | PBS submission scripts |

Every folder has its own README with that study's design and how to run it.
`R/README.md` covers the axes of `cate_methods()`, the orchestration profiles
and the grid contract.

## Scenarios

The binary and continuous studies share one set of treatment-effect scenarios
(`R/dgm_scenarios.R`); the missing-data studies use scenarios 1–4:

| scenario | treatment effect |
|---|---|
| 1 | none (null) |
| 2 | simple — continuous X4 |
| 3 | complex — X3 + X4 + X4·X5 |
| 4 | non-linear — cos(X4) |
| 5 | binary X3 |
| 6 | X3 + X4 |
| 7 | X3·X4 |
| 8 | X3 + X4 + X3·X4 |
| 9 | X4·X5 |
| 10 | exponential in X4 |

Results saved before 2026-09-26 use older scenario numbers; the map is in
`docs/DEVLOG.md`.

Both outcomes are one model, `E[Y | x, W] = m0(x) + W·τ(x)`. For a binary
outcome the treatment effect is on the **risk-difference** scale, with the
control risk bounded in [0.40, 0.60] (a 49% event rate). The binary modifiers
are the continuous ones with X4 and X5 through `tanh`, signs reversed, and
scaled per scenario to the largest effect the risk bounds allow. See
`missing/ADEMP.md`.

## Methods

| method | |
|---|---|
| Causal Forest | `grf::causal_forest` with cross-fitted nuisances |
| DR-RF | doubly-robust learner, random forest second stage |
| DR-SL | doubly-robust learner, SuperLearner throughout |
| DR-Oracle | true outcome model, known propensity |
| DR-Semi-Oracle | known propensity, estimated outcome model |

The crossfitting strategy `R/cate_models.R` uses, per method:

- **DR-RF, DR-Oracle, DR-Semi-Oracle** — whole-sample, out-of-bag: outcome
  forests fit separately in each arm (a T-learner, `t_learner_rf`; each unit's
  own-arm prediction OOB), no sample splitting, and an OOB stage-2 regression
  forest (`nuisance_rf` / `stage2_whole_rf`).
- **Causal Forest** — `grf`'s own internal cross-fitting (a plain
  `causal_forest(X, Y, W)` with no externally-supplied nuisances).
- **DR-SL** — a single leave-one-fold-out crossfit, with the *same* fold
  assignment shared by the nuisance stage and the stage-2 regression
  (`nuisance_sl` / `stage_2_sl`), rather than double-crossfit nuisances
  feeding a separately-split stage 2. The outcome model is one SuperLearner
  per arm, and each nuisance has its own library (`R/sl_library.R`).
## Metrics

**Point estimation** — bias, ATE bias, MSE, RMSE, MAE, correlation, Spearman
correlation, sign accuracy. `bias` is `estimate - truth` throughout.

**HTE detection** — BLP test p-value (`GenericML`), independence test p-value
(`coin`).

**Intervals** — marginal coverage, simultaneous coverage, mean width.

## Running a study

`qsub` submits to Imperial's HPC cluster (PBS) — those lines only work
there. `Rscript` lines run anywhere, including as a local smoke test.

```bash
cd missing/continuous/jobscripts   # jobscripts cd to ${PBS_O_WORKDIR}/..
qsub cts_miss_1.sh            # one array job per grid block, _1 ... _18 — cluster only
Rscript ../../../study.R check missing/continuous/cts_miss_config.R   # any missing runs? — runs locally too
qsub cts_miss_metrics.sh      # cluster only; reads one parameter combination at a time
```

### Submission order

No job reads another's output, so the blocks are independent. Submit the long
blocks first so that they do not run on alone at the end, and so that failures
in the bands and MI code show up early. Submit each block for both outcomes
together.

| order | scripts | block | walltime | jobs per outcome |
|---|---|---|---|---|
| 0 | `Rscript make_log_dirs.R` | log folders, once | | |
| 1 | `_1`, `_5` | `complete_data` MAR with adaptive `sample.fraction`; `multiple_imputation` with bands | 30 h, 24 h | 4,900 |
| 2 | `_2`–`_4` | other methods, with bands | 2 h | 25,200 |
| 3 | `_17`, `_18` | `multiple_imputation`, point estimates | 2 h | 13,200 |
| 4 | `_6`–`_16` | point estimates | 1 h | 107,200 |
| 5 | `Rscript study.R check <config_path>`, then `qsub <prefix>_rerun.sh` | failed runs | | |
| 6 | `<prefix>_metrics.sh` | metrics, once every run is in | 48 h | 1 |

Steps 1–2 cover runs 1–100, so the interval results can be checked before the
point-estimate blocks finish.

The array index is a **row number** of `study$grid`. Never filter or reorder the
grid — that renumbers every job. To run a subset:

```r
idx <- grid_indices(study, method = "complete_data")
```

A run that fails is found by `Rscript study.R check <config_path>`, which writes
`jobscripts/failed_ids.txt` and points `jobscripts/<prefix>_rerun.sh` at it.
Every jobscript writes its PBS output to a `jobscripts/logs*/` folder, which is
not in git, so create them once on the cluster before the first submit
(`Rscript make_log_dirs.R`). `Rscript check_all.R` on the login node counts
expected, found and missing runs for every study in `R/study_registry.R`.
`Rscript study.R collect` is not used for these studies: the metrics scripts
read one combination at a time rather than loading all 150,500 runs.

`docs/DEVLOG.md` holds the history: the bug ledger (A–S), the re-run campaign,
the scenario renumbering and each study's past status notes. Nothing there is
needed to read or run the code.

## Verifying a change

```bash
Rscript tests/run_tests.R               # quick invariants, no results needed
Rscript R/regression_check.R baseline   # before touching anything
Rscript R/regression_check.R verify     # after - every study identical
```

An intentional behaviour change (like the crossfitting strategy switch above)
is the one case where `verify` is *expected* to fail — re-baseline afterward
once the diffs are confirmed to be exactly the fields the change touched, so
the baseline is an equivalence reference for the next refactor again.

The harness fingerprints generated datasets, estimates **and** saved nuisance
structure, and runs each study in its own subprocess. It proves the code
reproduces the current behaviour on this machine; it is not a claim about the
cluster's numbers (R 4.5.3 locally, R 4.6.1 there - see Dependencies).

## Dependencies

Every result is produced inside one conda environment on the cluster,
`miss-env`. The jobscripts load the module `R/4.6.1-gfbf-2026.1` and then
activate it. `environment.yml` is `conda env export --no-builds` of it:

```bash
conda env create -f environment.yml
```

It pins R and the conda packages. `mice`, `missForest`, `SuperLearner`,
`earth`, `GenericML` and `coin` are not in the export: install them into the
environment at the versions in `sessionInfo_cluster.txt`, the `sessionInfo()`
of a session with all the study packages loaded. The packages the studies
depend on:

| | version |
|---|---|
| R | 4.6.1 |
| `grf` | 2.6.1 |
| `ranger`, `glmnet`, `gam` | 0.18.0, 5.0, 1.22-7 |
| `future`, `furrr` | 1.83.0, 0.4.0 |
| `mice`, `missForest`, `SuperLearner`, `earth`, `GenericML`, `coin` | in `sessionInfo_cluster.txt` |

**The local machine is not the same.** Smoke tests, `tests/run_tests.R` and
`R/regression_check.R` were run locally on R 4.5.3 with other package versions
(for example `grf` 2.5.0, `mice` 3.19.0).
Anything checked only locally, such as the `grf` weight-scale behaviour noted in
`R/missingness.R`, may differ on the cluster. Use `environment.yml` and
`sessionInfo_cluster.txt` to reproduce the cluster's numbers.
