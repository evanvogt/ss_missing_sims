##########
# title: fit all CATE models under various missingness settings and handlings
##########

# libraries
library(here)
library(dplyr)

# paths
path <- here()

# functions
source(here("missing/continuous/cts_miss_dgms.R"))
source(here("missing/continuous/cts_miss_models.R"))
source(here("missing/continuous/cts_miss_config.R"))
source(here("R", "utils.R"))

# simulation parameters
args <- as.numeric(commandArgs(trailingOnly = T))
i <- args[1]
# workers/grf_threads default to 2/1 when not supplied, which is how a bare
# `Rscript cts_miss_analysis.R 1` local smoke test runs.
workers <- if (length(args) >= 2 && !is.na(args[2])) args[2] else 2
grf_threads <- if (length(args) >= 3 && !is.na(args[3])) args[3] else 1

n_folds <- 10

# The grid lives in cts_miss_config.R and is NEVER filtered here: filtering
# renumbers the rows. To run a subset, select indices:
#   idx <- grid_indices(study, method = "complete_data")
param <- study$grid[i, ]
print(param)

scenario <- param$scenario
n <- param$n
prop <- param$prop
type <- param$type
mechanism <- param$mechanism
method <- param$method
run <- param$run

set <- "continuous_missing"

# bootstrap bands on runs 1..CI_RUNS only
ci <- if (run <= CI_RUNS) list(boot = CI_BOOT, sf = CI_SF, alpha = ALPHA)

# per-nuisance SuperLearner libraries - see R/sl_library.R
sl_lib <- sl_libraries(n)

# set up simulation seed
setup_rng_stream(run)

# data generation and missing data handling. complete_data is the reference arm:
# no missingness, but it carries the mask the other methods' amputation leaves.
gen <- if (method == "complete_data") {
  generate_continuous_reference_data(scenario, n, type = type, prop = prop,
                                     mech = mechanism)
} else {
  generate_and_process_continuous_data(
    scenario = scenario, n = n, return_truth = TRUE, type = type, prop = prop,
    mech = mechanism, method = method)
}
data <- gen$dataset
fmla_info <- get_continuous_oracle_info(scenario, gen$bW)

# fixed points every model predicts at: the query grid (bootstrap bands) and a
# test sample (point metrics), both fully observed. Neither takes RNG draws.
covs <- names(if (is.data.frame(data)) data else data[[1]])[-c(1, 2)]
test <- build_test_sample(scenario, set, n, N_TEST, covs)
Z_query <- build_query_grid(scenario, set, covs)
grid_truth <- build_query_grid_truth(scenario, set, gen$bW, Z_query)

# multisession workers are new R processes and inherit this, so setting it here
# controls their OpenMP thread pools
Sys.setenv(OMP_NUM_THREADS = grf_threads)

metaplan <- plan(multisession, workers = workers)
on.exit(plan(metaplan), add = TRUE)

if (method == "multiple_imputation") {
  result_list <- future_map(data, function(d) {
    run_all_cate_methods(
      data = d,
      n_folds = n_folds,
      ci = ci,
      Z_query = Z_query,
      Z_test = test$Z,
      num.threads = grf_threads
    )
  }, .options = furrr_options(seed = TRUE))
  warnings()

  # the imputed datasets are not saved, only Y and W
  results <- pool_mi_results(result_list, data,
                             c("causal_forest", "dr_random_forest", "dr_semi_oracle"),
                             ci)
  results$yw <- data[[1]][, c("Y", "W")]
} else {
  results <- run_all_cate_methods(
    data = data,
    n_folds = n_folds,
    sl_lib = sl_lib,
    fmla_info = fmla_info,
    ipw = if (method == "IPW") gen$ipw else NULL,
    ci = ci,
    Z_query = Z_query,
    Z_test = test$Z,
    num.threads = grf_threads
  )
  warnings()

  # adaptive sample.fraction, on the plain complete-data DGM
  if (!is.null(ci) && method == "complete_data" && mechanism == "MAR") {
    results$dr_random_forest_sf <- adaptive_sf_band(
      as.matrix(data[, -c(1, 2)]), data$Y, data$W, results$nuisances_rf,
      results$dr_random_forest$tau, results$dr_random_forest$tau_grid,
      as.matrix(Z_query), ALPHA, CI_BOOT)
  }
  results$data <- data
}
plan(metaplan)

# the per-unit bootstrap draws (n x CI_BOOT each) are not kept; the grid draws are
for (m in intersect(names(results), c(CATE_MODELS, "dr_random_forest_sf"))) {
  results[[m]]$draws <- NULL
}

results$truth <- gen$truth
results$grid_truth <- grid_truth
results$test_truth <- test$truth
# which covariates the amputation left missing (n x 5), and which of the n
# units the analysed data keeps - for the complete / incomplete-unit metrics
results$miss_mask <- gen$miss_mask
results$retained_indices <- gen$retained_indices

if (method == "IPW") {
  results$ipw <- gen$ipw
}

# Save results, under the path check/collect expect (combo_dir())
save_run(results, combo_dir(study, param), run)

print("Simulation completed!")
