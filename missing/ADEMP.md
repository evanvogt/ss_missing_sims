# ADEMP — missing covariates

Two studies with one design: `continuous/` and `binary/`. Shared code is in
`R/`; the grid is `missing_grid()` (`R/pipeline.R`).

## Aims

- How covariate missingness, under different mechanisms, affects CATE
  estimation, and which handling method costs least.
- Whether the half-sample bootstrap bands reach their nominal coverage, with and
  without missing data, and how to pool them after multiple imputation.
- How each model does at fixed test points it was not fitted on.
- How the complete-data estimators behave as n varies (n = 100–1000), and
  whether a data-chosen `sample.fraction` improves the bands.

## Design

Per outcome:

| | |
|---|---|
| scenarios | 1–5 (no HTE; −X4; X3 + X4 + X4·X5; cos(X4); X3) |
| n | `complete_data`: 100 (MAR only), 250, 500, 1000; every other method: 250, 500, 1000 |
| covariates | copula, exchangeable latent ρ = 0.5; X01–X03 auxiliary |
| amputed covariates | X1–X5 in every scenario, effect modifiers or not (X01–X05 never) |
| proportion incomplete | 0.3 (`mice::ampute`) |
| mechanism | MAR, MNAR-Y0, MNAR-τ (not scenario 1) |
| handling | `complete_data`, `complete_cases`, `IPW`, `mean_imputation`, `missing_indicator`, `regression`, `missforest`, `multiple_imputation`, `none` |
| runs | 500 per cell; bands, MI pooling and adaptive `sample.fraction` on runs 1–100 only |
| test points | a fixed query grid and a fixed test sample of 1000 fully observed units |

`complete_data` at n = 100 runs under MAR only: the MNAR `complete_data` rows
are the reference for the handling methods, which start at n = 250.

Grid, 191,500 rows per outcome, in blocks so each resource class is one
contiguous range. Within a block `run` varies fastest, then n, scenario,
mechanism, method. Rows are never filtered or reordered; the PBS array index is
the row number.

| rows | block | runs |
|---|---|---|
| 1–2,000 | `complete_data` × MAR, with bands and adaptive `sample.fraction` | 1–100 |
| 2,001–34,100 | `complete_data` × MNAR and the 7 single-dataset methods, with bands | 1–100 |
| 34,101–38,300 | `multiple_imputation`, with bands | 1–100 |
| 38,301–174,700 | `complete_data` and the 7 single-dataset methods, point estimates only | 101–500 |
| 174,701–191,500 | `multiple_imputation`, point estimates only | 101–500 |

## Data-generating mechanisms

Code: `R/dgm_scenarios.R`. Scenario sets `continuous_missing` and
`binary_missing`.

### Outcome model

`E[Y | x, W] = m0(x) + W·τ(x)`, `τ(x) = bW + g(x)`, `W ~ Bernoulli(0.5)`.
X1 and X2 are prognostic only. X3, X4, X5 are the potential effect modifiers;
each scenario's g uses some of them. X1–X5 and X01–X05 are drawn in every
scenario and every estimator sees all ten. `bW` is calibrated per n
(`calibrate_bW()`) so the average effect is the planned one.

- **Continuous:** `Y = 0.4 − 0.5·X1 + X2 + W·τ(x) + ε`, `ε ~ N(0, 0.5²)`.
- **Binary:** `Y ~ Bernoulli(m0(x) + W·τ(x))`, the effect on the
  risk-difference scale, so the true CATE is exactly `bW + g(x)`. Control risk
  `m0(x) = 0.40 + 0.20·plogis(−0.5·X1 + X2)`, in [0.40, 0.60] (mean ≈ 0.49).
  The event is harmful; treatment lowers its risk.

| scenario | continuous g(x) | binary g(x), s = `RD_SCALE_MISS` |
|---|---|---|
| 1 | 0 | 0 |
| 2 | −X4 | s·tanh(X4) |
| 3 | 2·X3 + 0.5·X4 − 0.5·X4·X5 | −s·(2·X3 + 0.5·t4 − 0.5·t4·t5) |
| 4 | cos(X4) | −s·cos(X4) |
| 5 | 2·X3 | −2·s·X3 |

t4 = tanh(X4), t5 = tanh(X5) keep the binary risks bounded. The binary signs are
reversed so the larger swing of an asymmetric scenario goes towards less
benefit, where the ceiling leaves room.

**Binary scale.** `RD_SCALE_MISS[k]` is the largest scale, floored to 3 dp, that
keeps every treated risk inside [0.01, 0.99] under MAR at n = 100–1000 and
under MNAR (±`bU`) at n = 250–1000: 0.096, 0.057, 0.222, 0.161 for scenarios
2–5. `R/bin_verify_hte.R` re-derives it; rerun it if `p0_lo`, `p0_hi`, `b0`,
`bU`, `RD_EPS` or the n change.

### Covariates

A latent `Z ~ N(0, R)` over (X1, X2, X3, X4, X5, X01, X02, X03), R exchangeable
with ρ = 0.5. X1 and X3 are thresholds of their latent columns (prevalences
0.4, 0.7); X2, X4, X5 are scaled latent columns (SD 1); X01–X03 are the latent
columns themselves. X04/X05 (a categorical pair) are drawn independently. So:

- the prognostic X1, X2 and the effect modifiers X3–X5 are correlated with one
  another (each 44% predictable, R², from the other seven latent columns);
- X01–X03 are **auxiliary**: in neither the outcome model nor the CATE, never
  amputed, but correlated with X1–X5 (latent R² ≈ 0.375 from the three), so they
  carry information, alongside Y, for `regression` imputation and the `IPW`
  model;
- τ(X3, X4, X5) and m0(X1, X2) are unchanged as functions.

Correlation changes E[g] only where the CATE multiplies two modifiers
(scenario 3's X4·X5) and the outcome SD / control event rate through
Cov(X1, X2); `calibrate_bW()` accounts for both. The correlation is what makes
the study informative: with independent covariates the imputation methods would
have nothing to impute from, and MAR would act as MCAR for the CATE.

### Mechanisms

- **MAR:** missingness depends on the observed covariates.
- **MNAR-Y0:** missingness driven only by an unobserved `U`, independent of X,
  which also shifts the control outcome, in both arms (continuous: `+ U`,
  `U ~ N(0, 1)`; binary: `+ 0.12·tanh(U)`, `U ~ N(0, 2²)`).
- **MNAR-τ** (`MNAR-tau` in the grid and paths): as MNAR-Y0, but `U` enters the
  treatment effect instead (same terms, treated arm only). Not run for
  scenario 1.

`bW` is calibrated ignoring `U`. `U` is drawn under **every** mechanism (after
the covariate block, before the continuous error) and used only under MNAR. So
within a run the three mechanisms share W, every covariate, the continuous
error and X04/X05; the MAR and MNAR outcomes differ by `U`'s term alone, and the
comparison across mechanisms is paired. The amputation still differs by design.
Draw order: `W, Z-block, U, [err], cats`. Each run is seeded by its run index
alone (`setup_rng_stream(run)`); scenarios share seeds within a run, and every
handling method sees the same amputed dataset within a (scenario, n,
mechanism, run).

**Binary `U` has its own scale.** `bU = 0.12` and `sU = 2`: `tanh(U)` is pushed
towards ±1, which strengthens the selection at no cost to the risk bounds (the
amputation standardises `U`). `RD_SCALE_MISS` above leaves room for it. The
binary mechanisms remain much weaker than the continuous ones, because a
Bernoulli outcome's own variance dominates (strength table below); complete
cases' ATE bias under MNAR-τ is −24% of the ATE.

### Amputation

Implementation: `R/missingness.R::introduce_missingness()`, one call to
`mice::ampute` per dataset, after the complete data are generated.

**Variables.** Y, W and X01–X05 are set aside before `ampute`: they are never
made missing and, under MAR, do not drive the missingness. All of X1–X5 can be
missing. Under MNAR-Y0 / MNAR-τ, `U` is appended as an extra, always-observed
column for the call and dropped afterwards; no handling method or estimator
sees it.

**Patterns.** Every observed/missing combination of X1–X5 except all-observed:

| mechanism | patterns | note |
|---|---|---|
| MAR | 30 | all-missing also dropped: a pattern must leave something observed to weight |
| MNAR-Y0, MNAR-τ | 31 | all-missing kept, since `U` stays observed in it |

Each covariate is missing for about 15% of units; 30% of units have at least
one missing covariate (complete cases ≈ 0.7·n).

**`ampute` settings** (package defaults unless stated):

- `prop = 0.3`, `bycases = TRUE`: 30% of *units* are incomplete.
- `freq`: equal, each unit is first allocated to one pattern with probability
  1/30 (MAR) or 1/31 (MNAR).
- `std = TRUE`: variables standardised before scoring.
- `cont = TRUE`, `type = "RIGHT"`: within its pattern, a unit becomes
  incomplete with probability logistic in its weighted sum score, shifted so the
  overall proportion is 0.3; high scores are the most likely to be missing.
- `mech = "MAR"` in every call; the mechanism is set by the weights:

| mechanism | weighted sum score |
|---|---|
| MAR | `ampute` default: weight 1 on each of X1–X5 *observed* in the pattern, 0 on those made missing |
| MNAR-Y0, MNAR-τ | user-supplied: weight 1 on `U`, 0 on X1–X5, in every pattern |

**What each mechanism implies.** From `missing/miss_dgm_checks.R`: one draw of
scenario 2 at n = 20,000 per outcome, bW calibrated at n = 500 so the true ATE
is the study's (continuous −0.27, binary RD −0.124). "CC" is complete cases
analysed with a correctly specified `lm(Y ~ W * covariates)`, whose CATE is
scored against the truth.

| | continuous | binary |
|---|---|---|
| AUC of incompleteness from X1–X5 (MAR / MNAR) | 0.71 / 0.51 | 0.71 / 0.51 |
| AUC of incompleteness from X01–X05 (MAR) | 0.66 | 0.66 |
| AUC of incompleteness from the IPW model, X01–X05 + W·Y (MAR / MNAR-Y0 / MNAR-τ) | 0.66 / 0.66 / 0.60 | 0.67 / 0.54 / 0.53 |
| IPW weights (stabilised), CV and max (MAR / MNAR-Y0 / MNAR-τ) | 0.19, 3.0 / 0.19, 3.1 / 0.13, 2.6 | 0.20, 3.1 / 0.04, 1.1 / 0.03, 1.1 |
| missing X4 minus observed X4, SD (MAR) | +0.30 | +0.36 |
| AUC of incompleteness from Y (MAR / MNAR-Y0 / MNAR-τ) | 0.54 / 0.66 / 0.58 | 0.52 / 0.53 / 0.51 |
| `U`'s share of Var(Y) (MNAR-Y0) | 45% | 4% |
| E[U-term \| complete], E[U-term \| incomplete] | −0.25, +0.60 | −0.02, +0.05 |
| CC ATE bias under MNAR-τ, % of the ATE | −89% | −24% |
| IPW ATE bias under MNAR-τ, % of the ATE | −44% | −4% (`complete_data`: −4%) |

- **MAR:** units with higher X1–X5 are more often incomplete. With correlated
  covariates the *missing values themselves* are shifted, so mean imputation is
  biased and the imputation models have something to learn. Selection is on X
  only, so CC stays unbiased for the CATE.
- **MNAR-Y0:** incompleteness is independent of X but, through `U`, tied to the
  outcome in *both* arms. The shift is the same in both arms (W is randomised),
  so it differences out of the CATE: CC is unbiased, and the methods that
  ignore Y (mean imputation, the indicator method) face MCAR-like X. For those
  methods it is **benign for the CATE**: it costs power (U is unplanned outcome
  variance) and makes the missingness indicators prognostic, not biased. The
  methods whose imputation or weighting model conditions on Y (`regression`,
  `missforest`, `multiple_imputation`, `IPW`) open a collider path,
  X → Y ← U → R: among the incomplete units Y is high *because of* U, so the
  model's X–Y relation is estimated where U is shifted. In continuous scenario 2
  this is small: complete-unit CATE bias about −0.02 for `regression` and `IPW`,
  against 0.003 for mean imputation and −0.003 for CC (τ's SD is about 1). For
  the binary outcome MNAR-Y0 is close to MCAR anyway.
- **MNAR-τ:** incompleteness is independent of X but tied to the treated arm's
  outcome only: the units with the largest individual effects are the most
  likely to be incomplete. Against the primary truth (averaged over `U`) CC is
  biased by a constant shift, E[U-term | complete]. No handling method that uses
  only X can remove it; one that uses the missingness itself can learn it (see
  "Estimands"). `IPW`, whose model sees Y by arm, partly corrects it:
  continuous ATE bias −0.12 against CC's −0.25, and binary −0.001 against
  −0.032. The imputation models with Y pay the collider price here too:
  `regression`'s complete-unit bias is −0.05 (continuous).

**Signatures: complete vs incomplete units.** The same check fits the correctly
specified lm to each handled dataset and scores its CATE on the complete and the
incomplete units separately. In continuous scenario 2 under MAR the
complete-unit RMSE is 0.02–0.12 for every method, but on the incomplete units it
is 0.50–0.66 for every imputation method - the floor from scoring against τ at
covariates they never saw - while CC has no incomplete units to be scored on.
Hence the split scoring under "Performance measures". By-arm imputation with
the outcome brings the slope of the CATE on the truth to 0.90
(`multiple_imputation`), 0.91 (`regression`) and 0.95 (`missforest`), against
0.86 for mean imputation and 0.84 for MI without Y and W. Under MAR, `IPW`'s
complete-unit CATE bias is −0.014 against CC's −0.001: its model is
misspecified, and here it has nothing to correct (continuous numbers from the
2026-09-30 run).

`Rscript missing/miss_dgm_checks.R` (from the repo root) reproduces these
checks: the copula, the amputation, how strongly each mechanism selects, the
pairing, and each method's signature.

## Estimands

- **Unit-level CATE τ(X) at the true, unamputed covariates, averaged over
  `U`** (continuous: mean difference; binary: risk difference). The same target
  under every mechanism and every handling method: the CATE as a function of X.
  It is evaluated at three sets of points: the analysed units, the query grid,
  and the test sample (below).
- Presence of heterogeneity, for the tests.

**Test points.** Both are fully observed and are predicted from every fitted
model.

- **Query grid** (`build_query_grid()`): a fixed grid over the covariates the
  scenario's CATE uses (X3 ∈ {0, 1}; X4, X5 on 5 points in [−2, 2]); everything
  else held at 0. One point for scenario 1. Scores the band coverage; truth from
  `build_query_grid_truth()`.
- **Test sample** (`build_test_sample()`): `N_TEST = 1000` units drawn from the
  scenario's DGM without `U`, under a fixed seed, so the covariates are
  identical in every run, method and mechanism and the run's own RNG stream is
  untouched. The truth varies with scenario and n through `bW`. Scores the point
  metrics out of sample. `missing_indicator`'s extra columns are 0 (observed).

**What the target implies for incomplete units.** No method sees an incomplete
unit's missing effect modifiers, so none can recover its τ(X) - at best
E[τ(X) | what is observed]. On those units every imputation method carries an
error floor that more data does not remove (about 0.5–0.7 RMSE in continuous
scenario 2, against about 0.02 on complete units), while `complete_cases` and
`IPW` are scored on their complete units alone. That is why the point metrics
are split by completeness (below). The test sample is fully observed and
does not have this floor.

**MNAR-τ: two candidate targets.** Under MNAR-τ, `U` drives the missingness and
sits in the treatment effect, so an incomplete unit's expected effect is
τ(X) + E[U-term | incomplete] and a complete unit's τ(X) + E[U-term | complete]
(continuous: about +0.59 and −0.25; binary: about +0.05 and −0.02).

- **Primary: τ(X).** The population CATE as a function of X, the same target as
  under MAR and MNAR-Y0. Methods that can see whether a unit is complete
  (`missing_indicator`, `none`, and forests on mean-imputed point masses) are
  scored against a target that ignores information they legitimately use, so
  they can look worse for learning something real.
- **Secondary: τ_R = τ(X) + E[U-term | complete or incomplete].** The CATE given
  the covariates *and* the unit's completeness. Scored as `bias_r`,
  `ate_bias_r`, `rmse_r`, `rmse_r_cu`, `rmse_r_iu` on MNAR-τ rows. Under it,
  complete cases' "bias" is their failure to adjust for selection, and the
  methods that learn from missingness are rewarded; but the target then depends
  on the mechanism, so absolute errors no longer compare across mechanisms.

The constants come from `u_term_by_completeness()` (`R/missingness.R`), a large
simulation of the DGM. Both truths are computed at metrics time.

## Methods

Handling method × estimator. Every handling method is one a researcher could
reasonably use in a secondary HTE analysis of an RCT.

### Missing-data handling

Implementation: `R/missingness.R::handle_missingness()`, applied to the amputed
dataset before any estimator sees it.

| method | what is done | analysed n |
|---|---|---|
| `complete_data` | no amputation; the complete-data reference (it still saves the mask its run's amputation would leave, so it can be split the same way) | n |
| `complete_cases` | drop units with any missing covariate | ≈ 0.7·n |
| `IPW` | complete cases, weighted by P̂(complete) / P̂(complete \| X01–X05, W, Y) | ≈ 0.7·n |
| `mean_imputation` | each missing value replaced by its column's observed mean | n |
| `missing_indicator` | mean imputation, plus a 0/1 indicator per amputed covariate | n |
| `regression` | single deterministic regression imputation, within each arm, Y as a predictor | n |
| `missforest` | single random-forest imputation (`missForest`), within each arm, Y as a predictor | n |
| `multiple_imputation` | 50 imputations by `mice` random forests within each arm, Y as a predictor, analysed separately and pooled | n |
| `none` | NAs passed to the estimator | n |

Per method:

- **`complete_cases`:** `complete.cases()` over all columns; the truth is subset
  to the same units, so the CATE is scored on the retained units only.
- **`IPW`:** a logistic regression of the complete-case indicator on the *fully
  observed* covariates (X01–X05) plus `W * Y`, fit on all n units. W alone
  cannot predict whether a *baseline* covariate is missing (it is randomised
  afterwards); `W * Y` lets the relation of missingness to the outcome differ by
  arm, which is how selection on the treatment effect shows up. Complete cases
  are weighted by P̂(complete) / their fitted probability, stabilised so the
  weights average about 1 (grf's forests are not invariant to the weights'
  scale: constant weights of 1 reproduce the unweighted forest exactly,
  constant weights of 1 / 0.7 move its predictions by about 0.02). No
  truncation. Under MAR the auxiliaries correlate with the X1–X5 values that
  drive missingness, so the model is informative but misspecified. Under MNAR it
  sees `U` only through Y; without `W * Y` the weights are close to constant
  (CV about 0.02) and IPW reproduces complete cases. The weights reach every fit
  that accepts them: grf `sample.weights` in every forest, **including the
  bootstrap refits**, and SuperLearner `obsWeights`. Truth subset as
  `complete_cases`.
- **`mean_imputation`:** column means over observed values, so the binary X1 and
  X3 are imputed with a fraction (their observed prevalence).
- **`missing_indicator`:** as `mean_imputation`, plus `X1_missing`–`X5_missing`
  appended as covariates, so every estimator sees 15 covariates instead of 10.
- **`regression`:** within each arm, for each incomplete covariate, `lm` of that
  covariate on the *fully observed* columns (X01–X05 and Y) among the arm's
  observed units, filled in with its predictions, no residual noise. The other
  amputed covariates are not predictors (no chaining).
- **Imputing within arm, with the outcome.** `missforest`, `multiple_imputation`
  and `regression` impute **separately in each treatment arm**, with Y among the
  predictors (`impute_by_arm()`). An imputation model that leaves Y out imputes X
  independently of the outcome, which pulls every X-Y association, and so the
  heterogeneity, towards zero; a pooled model with Y but main effects only would
  still flatten the W×X interactions that are the CATE. W is constant within an
  arm, so it is not a predictor. Excluding Y and W gives a slope of the CATE on
  the truth of 0.84 for `multiple_imputation` in continuous scenario 2 at large
  n, against 0.90 by arm with Y.
- **`missforest`:** `missForest` on each arm's covariates plus Y, binary columns
  (X1, X3, and Y for a binary outcome) as factors so they are imputed by
  classification forests and stay 0/1. Package defaults: 100 trees, `mtry` 3, up
  to 10 iterations. One completed dataset.
- **`multiple_imputation`:** `mice(m = 50, method = "rf")` in each arm
  (`mice.impute.rf`, 10 trees; imputations are observed donor values, so X1 and
  X3 stay 0/1), default 5 iterations, every other column of the arm (Y
  included) as predictors. Imputation *i* of the two arms is recombined into the
  original row order. Each of the 50 completed datasets is analysed separately
  (no `dr_oracle`, no `dr_superlearner`); per unit the pooled estimate is the
  mean of the 50 CATE estimates and the pooled variance is Rubin's
  `W̄ + (1 + 1/50)·B` (`combine_mi()`). The per-imputation CATEs (`tau_mi`),
  W̄ and B are saved. **The 50 imputed datasets are not saved**; only Y and W
  (`yw`).
- **`none`:** the amputed data go straight to the estimators. Only the grf
  estimators accept NAs, so only `causal_forest` and `dr_random_forest` run.

### Estimators

Code: `R/cate_models.R::cate_methods()`; SuperLearner set-up in
`R/sl_library.R`. Covariates are every column after Y and W of the handled
dataset, unscaled.

| method | description |
|---|---|
| `causal_forest` | grf `causal_forest(X, Y, W)`, internal cross-fitting; τ̂ is the OOB prediction |
| `dr_random_forest` | DR-learner: per-arm outcome forests (own-arm predictions OOB), RF propensity, OOB RF second stage |
| `dr_superlearner` | DR-learner: SuperLearner per-arm outcome models and propensity, single cross-fit (V = 4, 5, 10 at n = 100, 250, ≥ 500), SuperLearner second stage |
| `dr_oracle` | DR-learner with the true outcome mean and propensity 0.5, evaluated at the covariates *as handled* (the imputed values), so it isolates the nuisance-model error but not the imputation error |
| `dr_semi_oracle` | DR-learner with the known propensity 0.5 and per-arm outcome forests as in `dr_random_forest` (refitted) |

| method | `causal_forest` | `dr_random_forest` | `dr_superlearner` | `dr_oracle` | `dr_semi_oracle` |
|---|---|---|---|---|---|
| `complete_data`, `complete_cases`, `IPW`, single imputations | ✓ | ✓ | ✓ | ✓ | ✓ |
| `multiple_imputation` | ✓ (pooled) | ✓ (pooled) | — | — | ✓ (pooled) |
| `none` | ✓ | ✓ | — | — | — |

**DR pseudo-outcome**, shared by every DR-learner:

$$\hat\phi_i = \hat\mu_1(x_i) - \hat\mu_0(x_i) + \frac{(Y_i - \hat\mu_{W_i}(x_i))(W_i - \hat e(x_i))}{\hat e(x_i)(1 - \hat e(x_i))}$$

The CATE is the second-stage regression of φ̂ on X. Estimated propensities in
`dr_random_forest` and `dr_superlearner` are trimmed to [0.05, 0.95]; the causal
forest's internal propensity is not.

**Forests.** All grf at its defaults: 2000 trees, `sample.fraction` 0.5, honest
splitting (`honesty.fraction` 0.5, pruned), `min.node.size` 5, `mtry` =
min(⌈√p⌉ + 20, p), no tuning. Only the bootstrap forests change a setting
(`sample.fraction = CI_sf`).

- `dr_random_forest` (whole sample, no sample splitting): μ̂0, μ̂1 are one
  regression forest of Y on X per arm; a unit's own-arm prediction is OOB and
  its other-arm prediction comes from a forest that never saw it. ê is a
  regression forest of W on X (OOB, trimmed). Stage 2 is a regression forest of
  φ̂ on X; τ̂ is its OOB prediction.
- `dr_superlearner`: per fold k, stage 1 fits one SuperLearner of Y on X per arm
  and one of W on X on the rows outside k, predicts fold k, trims ê and forms φ̂
  there; stage 2 fits a SuperLearner of φ̂ on X outside k and predicts fold k.
  Same folds throughout.

**Test points.** Each model also predicts at the query grid and the test sample,
saved as `tau_grid` and `tau_test`. The DR-learners predict from the stage-2
forest fitted on all units (not OOB); `dr_superlearner` averages its V fold
fits. The multiple-imputation arm averages each imputation's predictions.

### SuperLearner (`dr_superlearner` only)

| model | family | meta-learner |
|---|---|---|
| propensity | binomial | `method.NNloglik` |
| outcome, continuous | gaussian | `method.NNLS` |
| outcome, binary | binomial | `method.NNloglik` |
| CATE (stage 2) | gaussian | `method.NNLS` |

- Ensemble weights come from SuperLearner's internal 10-fold CV within each
  cross-fitting training set.
- Before each fit every candidate is fit alone with 2-fold CV
  (`pretest_superlearner`); learners that error or give non-finite predictions
  are dropped and recorded in `sl_dropped`. If every candidate fails the library
  is `SL.mean` alone. A failed fit predicts the training mean, with a warning.
- Libraries (`sl_libraries(n)`), one per nuisance; the outcome library is sized
  to about half the training rows (one arm):

| | n = 100 | n = 250 | n ≥ 500 |
|---|---|---|---|
| propensity | mean, glm | same | same |
| outcome (per arm) | mean, lasso, ranger (min.node.size 25) | + glm, gam | + earth |
| CATE (stage 2) | mean, glm, lasso (lambda.min and lambda.1se), gam, ranger (min.node.size 25) | + lasso on pairwise interactions (both tunings), earth | same |

Candidates use SuperLearner's wrapper defaults unless stated: `SL.glmnet` lasso at
`lambda.min`; `SL.glmnet.1se` at `lambda.1se`; `SL.glmnet.int(.1se)` lasso on
all main effects and pairwise interactions; `SL.gam` 2-df smoothing spline for
covariates with more than 4 unique values; `SL.earth` degree 2, penalty 3;
`SL.ranger.ns25` 500 trees, `mtry` 3, `min.node.size` 25.

### Heterogeneity tests

Run per model on the fitted units (`run_blp_whole()`,
`run_independence_test_whole()`).

**BLP** (GenericML `BLP`): weighted least squares of Y, weights 1/(ê(1 − ê)), on
an intercept, μ̂0(x), (W − ê) and (W − ê)(τ̂(x) − mean τ̂). The test is on the last
coefficient β2, using the estimator's own stage-1 nuisances (e = 0.5 and the
arm's true μ0 for the oracles). Two p-values: `BLP_p`, two-sided with
homoskedastic SEs (saved at estimation time), and `BLP_p_os`, one-sided
(H1: β2 > 0) with HC3 SEs (recomputed at metrics time by `blp_inputs()`). Two
because a τ̂ that ranks units in reverse gives β2 < 0, which is not evidence of
heterogeneity but gets the same two-sided p, and because the residual variance
is not constant.

**Independence test** (coin `independence_test(τ ~ X, teststat = "quadratic")`,
asymptotic χ²): `indep_cate` (τ̂ against the covariates) and `indep_po` (the DR
pseudo-outcome against the covariates; not reported for `causal_forest`, which
shares `dr_random_forest`'s). Its quadratic statistic is built from linear
correlations, so it has almost no power against an effect with no linear
component (scenario 4's cos X4, the X4·X5 term).

A constant τ̂ gives `NA` for every test.

**True-CATE tests.** The BLP (both p-values) and `indep_cate` are also run on
the true CATE with the true nuisances (τ, μ̂0 = true m0, ê = 0.5)
(`run_true_cate_tests()`): the tests' behaviour with no estimation error. `NA`
for scenario 1 (constant τ) and for `multiple_imputation` (no single dataset is
saved).

### Pooling the `multiple_imputation` arm's HTE tests

Not decided, so no rule is applied. Each MI arm (`causal_forest`,
`dr_random_forest`, `dr_semi_oracle`) carries `mi_tests`, a 50-row table from
`mi_test_table()` with what any candidate rule needs:

| columns | for |
|---|---|
| `blp_estimate`, `blp_se`, `blp_df` | Rubin's rules on the BLP coefficient |
| `blp_se_hc3` (same estimate and df) | Rubin's rules for the `BLP_p_os` version |
| `indep_{cate,po}_stat`, `indep_{cate,po}_df` | a statistic-pooling rule such as D2 |
| `blp_p`, `blp_p_os`, `indep_cate_p`, `indep_po_p` | a p-value combination rule (Fisher, Stouffer, median p) |

`blp_se_hc3` and `blp_p_os` are computed at estimation time here, because the MI
arm keeps no per-imputation nuisances. A rule can be applied at metrics time
with no re-run. Until then `hte_test_metrics()` reports `NA` for MI arms:
"not pooled yet", not "the test failed".

### Confidence intervals

Runs 1–100 only (`CI_RUNS`).

**Half-sample bootstrap band** (`R/bootstrap_ci.R`), B = `CI_BOOT` = 200,
α = 0.05, `sample.fraction` = `CI_sf` = 0.5, for `causal_forest`,
`dr_random_forest`, `dr_oracle` and `dr_semi_oracle`:

1. In each draw, refit the second stage on an unstratified half sample
   (DR-learners: a regression forest on the fixed pseudo-outcomes; causal
   forest: with `Y.hat` and `W.hat` fixed). IPW weights go to these refits.
2. Form the roots `tau_full − tau_half`; in-half units are predicted OOB, the
   rest out of sample.
3. Standardise the roots by their bootstrap SD.
4. The critical value is the 1 − α quantile of the per-draw maximum, over
   units, of the absolute standardised roots: a 95% simultaneous band.

The band is built over the fitted units and, separately, over the query grid
(`grid_lb` / `grid_ub`). The per-unit bootstrap draws are not saved; the grid
draws are.

**After multiple imputation.** The bands are built on each of the 50
imputations and pooled three ways (`combine_mi_ci()`), over the units and over
the grid:

| strategy | pooling |
|---|---|
| `pooled` | empirical quantiles of bootstrap replicates stacked across imputations |
| `mib` | Rubin's rules variance; critical value averaged over imputations |
| `hybrid` | one variance and one critical value from the stacked draws |

**Adaptive `sample.fraction`** (`adaptive_sf_band()`; `dr_random_forest` on
`complete_data` × MAR only, saved as `dr_random_forest_sf`). `find_optimal_sf()`
picks, from 0.05, 0.10, …, 0.50, the `sample.fraction` whose band covers the
plug-in truth τ̂ closest to 1 − α = 0.95:

1. For each candidate, repeat 50 times: resample the pseudo-outcome residuals
   around τ̂ (whole sample, with replacement), re-estimate the CATE from τ̂ plus
   the resampled residuals, build the half-sample band (B = 100), and record
   its marginal coverage of τ̂ and mean width.
2. Pick the candidate whose mean coverage is closest to 0.95.
3. Build the final band on the observed data at that value (B = 200), over the
   units and the query grid.

## Performance measures

### Point metrics

Per run (`cate_metrics()`), then averaged over runs within each (scenario, n,
mechanism, method, model) cell, on all 500 runs:

- bias, ATE bias, relative ATE bias
- MSE, RMSE, MAE
- Pearson and Spearman correlation (0 in scenario 1, where τ is constant), sign
  accuracy
- HTE test rejection rates (`BLP_p`, `BLP_p_os`, `indep_cate`, `indep_po`;
  type I error in scenario 1, power otherwise), and the same for the true-CATE
  tests; runs with an `NA` p-value are left out and counted in `n_na_*`. Not
  yet pooled for `multiple_imputation`.
- `n_na` (units with no estimate)

**Every point metric on three sets of units** (`cate_metrics_split()`), using the
mask (`miss_mask`) and `retained_indices` each run saves:

| suffix | units | use |
|---|---|---|
| none | all analysed units (≈ 0.7·n for `complete_cases` / `IPW`, n otherwise) | not comparable across those two groups |
| `_cu` | complete units only | **the comparison across methods** - every method has them |
| `_iu` | incomplete units only (`NA` for `complete_cases` / `IPW`) | the error floor of scoring against τ at unseen covariates |
| `_test` | the 1000-unit test sample | out of sample; every method predicts it |

**Comparisons with `complete_data`** (same scenario, n, mechanism, run, model):

- `rel_efficiency_test` = MSE_test / MSE_test of `complete_data`, and
  `rel_efficiency_cu` = MSE_cu / MSE_cu of `complete_data`: the headline
  efficiency measures. `rel_efficiency` (all units) is `NA` for `complete_cases`
  and `IPW`, which analyse fewer units; `rel_efficiency_iu` on the incomplete
  units.
- `bias_diff_complete_cu`, `bias_diff_complete_test` = bias minus the
  `complete_data` bias: the bias the missingness and the handling add. A
  difference, not a ratio: the complete-data bias is often near zero.

**Comparing mechanisms.** The complete / incomplete split is the amputation's,
so it is a different set of units under each mechanism (MAR's complete units
have lower X1–X5, so a different spread of τ); and MNAR-Y0's `U` adds outcome
variance to the `complete_data` arm itself (continuous power 81% → 54%). So
mechanisms are compared only through the within-mechanism measures above, never
through absolute `_cu` / `_iu` errors. The test sample is the same under every
mechanism.

`rel_bias_cate`, the per-unit `(est − true) / true`, is computed but not
reported: the true CATE crosses zero in scenarios 2–5.

**MNAR-τ secondary truth:** `bias_r`, `ate_bias_r`, `rmse_r`, `rmse_r_cu`,
`rmse_r_iu` - see "Estimands".

### Interval metrics

Per run (runs 1–100), one row per (model, strategy), where `strategy` is
`single` (one dataset), `pooled` / `mib` / `hybrid` (multiple imputation) or
`adaptive_sf`. Nominal coverage is 0.95.

- **marginal coverage:** the proportion of units covered by their own interval,
  on all units and split `_cu` / `_iu` (`NA` for `complete_cases` / `IPW`).
- **simultaneous coverage:** whether the band covers every unit.
- **mean interval length.**
- **query grid** (`_grid`): the same three measures against the grid's truth,
  plus bias-eliminated marginal and simultaneous coverage (`be_interval_metrics()`):
  coverage of the across-run mean estimate at each grid point
  (`grid_be_reference()`), which separates miscalibration from bias.
- **`adaptive_sf` rows** also carry `optimal_sf`, the chosen value, and
  `plugin_coverage`, the calibration's own mean coverage of τ̂ at that value;
  the gap between it and the true-τ coverage shows how much of τ̂'s bias the
  calibration misses.

### Monte Carlo error

- Rejection rates and coverages are per-run 0/1 indicators with a binomial MCSE.
  With 100 interval runs the coverage MCSE is about 0.02.
- Methods are paired within a run (same data, same amputation), so compare them
  through per-run differences, with MCSE sd(diff)/√runs. Scenarios share seeds
  within a run, so their errors are correlated: compute MCSEs per scenario,
  never pooled.
