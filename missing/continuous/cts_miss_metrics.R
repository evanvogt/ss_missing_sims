##########
# title: metrics for missing covariates, continuous outcome
##########
# The pipeline lives in R/metrics.R. Grouping columns come from the study
# config, so this script carries only what is specific to missing covariates,
# continuous outcome. Results are read and scored one parameter combination at
# a time, so the whole study is never in memory at once.
#
# Writes, to study$res_path:
#   cts_miss_metrics.RDS          one row per (run, model): point metrics on the
#                                 fitted units (all / _cu / _iu) and on the test
#                                 sample (_test), and the HTE-test p-values
#   cts_miss_ci_metrics.RDS       one row per (run <= CI_RUNS, model, strategy):
#                                 coverage and width of the bootstrap bands, over
#                                 the units and over the query grid (_grid)
#   cts_miss_true_cate_tests.RDS  HTE tests on the true CATE

library(here)
source(here("missing/continuous/cts_miss_config.R"))
source(here("R", "metrics.R"))
source(here("R", "cate_models.R"))
source(here("R", "missingness.R"))

# MNAR-tau's secondary truth, tau + E[U_term | complete or incomplete] - see
# cate_metrics_split() in R/metrics.R and missing/ADEMP.md, "Estimands"
U_SHIFT <- u_term_by_completeness("continuous_missing")

ROW_DROPPING <- c("complete_cases", "IPW")

# every point metric on all analysed units, the complete units (_cu, the subset
# every method shares), the incomplete units (_iu) and the test sample (_test)
point_fn <- function(model_res, true_tau, model, sim_res, keys) {
  bind_cols(
    cate_metrics_split(model_res$tau, true_tau, keys$scenario,
                       sim_res$miss_mask, sim_res$retained_indices,
                       r_shift = if (keys$mechanism == "MNAR-tau") U_SHIFT),
    rename_with(cate_metrics(model_res$tau_test, sim_res$test_truth$tau, keys$scenario),
                ~ paste0(.x, "_test")),
    hte_test_metrics(model_res, sim_res, model)
  )
}

# Band metrics. One row per strategy: "single" (one dataset), "pooled" / "mib" /
# "hybrid" (multiple imputation, R/bootstrap_ci.R), "adaptive_sf" (DR-RF at the
# calibrated sample.fraction). Grid coverage is against the query grid's truth;
# the be_ columns against the across-run mean estimate at each grid point.
ci_fn <- function(model_res, true_tau, model, sim_res, keys, be_ref) {
  adaptive <- model == "dr_random_forest_sf"
  strategies <- if (adaptive) "adaptive_sf"
  else if (!is.null(model_res$lb_pooled)) c("pooled", "mib", "hybrid")
  else if (!is.null(model_res$hb_lb)) "single"
  if (is.null(strategies)) return(tibble(strategy = NA_character_))

  model_name <- if (adaptive) "dr_random_forest" else model
  ref <- be_reference_for(be_ref, keys, model_name, study$path_cols)

  bind_rows(lapply(strategies, function(s) {
    own <- s %in% c("single", "adaptive_sf")
    nm <- if (own) c("hb_lb", "hb_ub", "grid_lb", "grid_ub")
    else paste0(c("lb_", "ub_", "grid_lb_", "grid_ub_"), s)
    row <- bind_cols(
      tibble(model = model_name, strategy = s),
      interval_metrics_split(model_res[[nm[1]]], model_res[[nm[2]]], true_tau,
                             sim_res$miss_mask, sim_res$retained_indices))
    glb <- model_res[[nm[3]]]
    gub <- model_res[[nm[4]]]
    if (!is.null(glb)) {
      row <- bind_cols(
        row,
        rename_with(interval_metrics(glb, gub, sim_res$grid_truth$tau), ~ paste0(.x, "_grid")),
        rename_with(be_interval_metrics(glb, gub, ref), ~ paste0(.x, "_grid")))
    }
    if (adaptive) {
      cc <- model_res$coverage_curve
      row$optimal_sf <- model_res$optimal_sf
      row$plugin_coverage <- cc$mean_coverage[which.min(abs(cc$sf - model_res$optimal_sf))]
    }
    # the row-dropping methods have no incomplete units to score
    if (keys$method %in% ROW_DROPPING) row[grepl("_iu$", names(row))] <- NA_real_
    row
  }))
}

cmb <- combos(study)
scored <- lapply(seq_len(nrow(cmb)), function(i) {
  cat("combination", i, "of", nrow(cmb), "\n")
  if (!dir.exists(combo_dir(study, cmb[i, ]))) return(NULL)
  res <- get_results(study, workers = 1, combo_idx = i)
  if (nrow(res) == 0) return(NULL)
  be_ref <- grid_be_reference(study, res, models = CI_MODELS)
  list(
    point = compute_metrics(study, res, models = CATE_MODELS, per_model = point_fn),
    ci = compute_metrics(
      study, res, models = c(CI_MODELS, "dr_random_forest_sf"),
      per_model = function(model_res, true_tau, model, sim_res, keys) {
        ci_fn(model_res, true_tau, model, sim_res, keys, be_ref)
      }),
    # BLP and independence tests on the true CATE instead of an estimated one
    # (true nuisances too - see run_true_cate_tests() in R/cate_models.R).
    # multiple_imputation rows are NA: no single dataset is saved.
    tests = compute_run_metrics(study, res, true_cate_test_row)
  )
})
scored <- scored[!vapply(scored, is.null, logical(1))]
pull <- function(part) bind_rows(lapply(scored, `[[`, part))

metrics <- pull("point")

# Comparisons against the complete-data reference arm, same (scenario, n,
# mechanism, run, model). rel_efficiency_test (on the test sample, which every
# method predicts) and rel_efficiency_cu are the headlines. The all-unit
# rel_efficiency is kept only for the methods that analyse every unit: for
# complete_cases and IPW it would divide a ~70% sample's MSE by a full one. The
# bias comparisons are differences, not ratios - bias_complete is often near
# zero, so a per-run ratio is unstable (missing/ADEMP.md).
ref_by <- setdiff(c(study$path_cols, "run", "model"), "method")

complete_ref <- metrics %>%
  filter(method == "complete_data") %>%
  select(all_of(ref_by), mse_complete = mse, mse_cu_complete = mse_cu,
         mse_iu_complete = mse_iu, bias_complete = bias,
         bias_cu_complete = bias_cu, mse_test_complete = mse_test,
         bias_test_complete = bias_test)

metrics <- metrics %>%
  left_join(complete_ref, by = ref_by) %>%
  mutate(rel_efficiency = if_else(method %in% ROW_DROPPING, NA_real_,
                                  mse / mse_complete),
         rel_efficiency_cu = mse_cu / mse_cu_complete,
         rel_efficiency_iu = mse_iu / mse_iu_complete,
         rel_efficiency_test = mse_test / mse_test_complete,
         bias_diff_complete = if_else(method %in% ROW_DROPPING, NA_real_,
                                      bias - bias_complete),
         bias_diff_complete_cu = bias_cu - bias_cu_complete,
         bias_diff_complete_test = bias_test - bias_test_complete)

if (all(is.na(metrics$rel_efficiency_cu))) {
  warning("rel_efficiency_cu is NA everywhere - is the complete_data arm collected?")
}

saveRDS(metrics, file.path(study$res_path, "cts_miss_metrics.RDS"))
saveRDS(pull("ci") %>% filter(!is.na(strategy)),
        file.path(study$res_path, "cts_miss_ci_metrics.RDS"))
saveRDS(pull("tests"), file.path(study$res_path, "cts_miss_true_cate_tests.RDS"))

print("metrics calculated!")
