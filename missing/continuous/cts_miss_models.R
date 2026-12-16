##########
# title: CATE model fitting functions - missing covariates and continuous outcome
##########
# The estimators live in R/cate_models.R. This file is the missing-data
# continuous study's configuration of them: the "missing" orchestration profile,
# which skips the arms needing a complete covariate matrix when X still has NAs,
# and threads `ipw` through as grf sample.weights / SuperLearner obsWeights.
#
# combine_mi (Rubin's rules across imputations) also lives in R/cate_models.R.

source(here::here("R", "cate_models.R"))

#' @param ci NULL, or list(boot = , sf = , alpha = ) for half-sample bootstrap bands
#' @param Z_query,Z_test query-grid and test-sample covariates to predict at
#'   (cate_methods())
run_all_cate_methods <- function(data, n_folds = 10, sl_lib = NULL,
                                 fmla_info = NULL, ipw = NULL, ci = NULL,
                                 Z_query = NULL, Z_test = NULL,
                                 num.threads = NULL, verbose_timing = FALSE) {
  cate_methods(data, n_folds = n_folds, sl_lib = sl_lib, fmla_info = fmla_info,
               family = gaussian(), ipw = ipw, ci = ci, profile = "missing",
               Z_query = Z_query, Z_test = Z_test,
               num.threads = num.threads, verbose_timing = verbose_timing)
}
