##########
# title: half-sample bootstrap confidence intervals for CATE estimates
##########
# Shared by missing/continuous/ and missing/binary/.
#
# Method: draw B half-samples, refit the second stage on each,
# and form the "half-sample root" tau_full - tau_half. The intervals are
# simultaneous over units: each root is standardised by its own bootstrap SD, the
# maximum over units is taken within each draw, and the (1 - alpha) quantile of
# that maximum sets a single critical value. That is why S_star is a scalar.
# The maximum is of |root| / SD, so both tails are already folded in - the
# (1 - alpha) quantile gives a two-sided (1 - alpha) band, and splitting alpha
# again (1 - alpha/2) would give a (1 - alpha/2) band, i.e. 97.5% at alpha = 0.05.
#
# No rescaling constant appears anywhere, and that is not an oversight: the half
# sample is nested in the full sample, so Cov(tau_n, tau_n/2) ~ Var(tau_n) and
# Var(tau_n - tau_n/2) ~ (2^2g - 1) Var(tau_n) for an estimator converging at
# rate g. At the parametric g = 1/2 that factor is exactly 1. A forest converging
# more slowly than that has roots which understate the target variance, which is
# one mechanism behind the sub-nominal coverage these studies keep measuring.
#
# Two bootstraps live here, both for a whole-sample stage 2 scored by its OOB
# predictions: cf_oob_half_boot (causal forest) and rf_oob_half_boot (DR-learner).

library(grf)
library(future)
library(furrr)

#' Turn a matrix of half-sample roots into a simultaneous interval
#'
#' @param draws n x B matrix of (tau - tau_half)
#' @param tau the point estimates the interval is centred on
#' @param na.rm whether to skip NA roots. FALSE (the default) is the behaviour
#'   every caller that fills every cell wants. The OOB
#'   bootstraps' "out-of-half only" band masks the in-half cells,
#'   which leaves each unit ~B/2 roots and makes the column max a supremum over
#'   ~n/2 rather than n units - a smaller sup, so a smaller S_star. That is a
#'   property of the construction, not of this function.
simultaneous_band <- function(draws, tau, alpha, na.rm = FALSE) {
  lambda_hat <- apply(draws, 1, var, na.rm = na.rm)
  draws_norm <- abs(draws) / sqrt(lambda_hat)
  col_max <- apply(draws_norm, 2, max, na.rm = na.rm)
  S_star <- quantile(col_max, 1 - (alpha))

  margin <- sqrt(lambda_hat) * S_star

  list(hb_lb = tau - margin, hb_ub = tau + margin, draws = draws)
}

# ---- whole-sample (OOB) arms ------------------------------------------------
#
# The arms whose stage 2 is one forest over the whole sample, scored by its own
# out-of-bag predictions. One forest is refit per draw on an unstratified half
# sample, and tau_half is assembled by oob_half_predict.

#' Draw an unstratified half sample
#'
#' The whole-sample/OOB arms have no fold structure to preserve, so the half
#' sample is a plain floor(n/2) draw without replacement.
oob_half_sample <- function(n_obs) {
  keep <- rep(FALSE, n_obs)
  keep[sample(n_obs, floor(n_obs / 2), replace = FALSE)] <- TRUE
  keep
}

#' Assemble tau_half for a whole-sample forest
#'
#' In-half rows take the half forest's own OOB predictions - the same functional
#' the point estimate is, since predict() with no newdata restricts each row to
#' its out-of-bag trees. Out-of-half rows were never seen by the forest at all,
#' so a plain newdata prediction is already honest for them.
#'
#' Neither branch is contaminated by the row's own outcome. The one asymmetry is
#' tree count: an OOB prediction averages the (1 - sample.fraction) share of
#' trees while a newdata prediction averages all of them, which at grf's default
#' num.trees is second-order Monte Carlo noise beside the statistical variance.
oob_half_predict <- function(forest, X, keep) {
  tau_half <- numeric(length(keep))
  tau_half[keep]  <- predict(forest)$predictions
  tau_half[!keep] <- predict(forest, newdata = X[!keep, , drop = FALSE])$predictions
  tau_half
}

#' Both OOB bands from one set of half-sample roots
#'
#' There are two defensible ways to score an OOB half-sample refit, and they come
#' off identical resamples and identical forest fits - so this is a paired
#' contrast, not two independent bootstraps, and masking costs nothing.
#'
#'   hb_*     every unit scored in every draw (oob_half_predict as-is)
#'   hb_out_* only rows the half forest never saw; in-half cells masked to NA,
#'            which leaves each unit ~B/2 roots and makes S_star a sup over ~n/2
#'            rather than n units. sup of |N(0,1)| grows like sqrt(2 log m), so
#'            at n = 500 that predicts a band roughly 6% narrower. Whether it
#'            shows up once the roots are correlated is a question for the study,
#'            not something to assume here.
#'
#' @param roots n x B matrix of (tau - tau_half)
#' @param kept n x B logical, TRUE where the row was in that draw's half sample
oob_bands <- function(roots, kept, tau, alpha) {
  roots_out <- roots
  roots_out[kept] <- NA_real_

  band_all <- simultaneous_band(roots, tau, alpha)
  band_out <- simultaneous_band(roots_out, tau, alpha, na.rm = TRUE)

  list(hb_lb = band_all$hb_lb, hb_ub = band_all$hb_ub,
       hb_out_lb = band_out$hb_lb, hb_out_ub = band_out$hb_ub,
       draws = roots)
}

#' Half-sample bootstrap for a whole-sample (OOB) DR-learner second stage
#'
#' Pseudo-outcomes are held fixed and sliced - only the final-stage forest is
#' refit.
#'
#' @param po pseudo-outcomes, an n-vector (a whole-sample stage 2 has no fold
#'   columns to choose between)
#' @param fold_indices,fold_list accepted and ignored: a whole-sample arm has no
#'   folds.
#' @param Z_query,tau_grid optional covariate-grid points and the full-sample
#'   forest's prediction there (R/cate_models.R's stage2_whole_rf(..., Z_query))
#'   - when both are supplied, each draw's already-fitted half-sample forest is
#'   also used to predict at Z_query (every grid point is out-of-sample for
#'   every half-forest by construction, so there is no OOB/newdata choice to
#'   make here the way oob_half_predict() has to make for observed rows - one
#'   predict(newdata=Z_query) call covers every draw), and a second
#'   simultaneous_band() over grid points is returned as grid_lb/grid_ub/
#'   grid_draws. NULL (default, for both) adds nothing.
#' @param ipw optional length-n weights, as the full-sample fit used; NULL is
#'   the unweighted fit
rf_oob_half_boot <- function(X, Y, W, po, tau, CI_boot = 200, CI_sf = 0.5,
                             alpha = 0.05, fold_indices = NULL, fold_list = NULL,
                             Z_query = NULL, tau_grid = NULL, ipw = NULL) {

  n_obs <- nrow(X)
  stopifnot(is.vector(po), length(po) == n_obs)
  stopifnot(is.null(Z_query) == is.null(tau_grid))

  res <- future_map(seq_len(CI_boot), function(b) {
    keep <- oob_half_sample(n_obs)
    half_rf <- regression_forest(X[keep, ], po[keep], sample.fraction = CI_sf,
                                 sample.weights = ipw[keep])
    out <- list(root = tau - oob_half_predict(half_rf, X, keep), keep = keep)
    if (!is.null(Z_query)) {
      out$root_grid <- tau_grid - predict(half_rf, newdata = Z_query)$predictions
    }
    out
  }, .options = furrr_options(seed = TRUE))

  bands <- oob_bands(do.call(cbind, lapply(res, `[[`, "root")),
                     do.call(cbind, lapply(res, `[[`, "keep")),
                     tau, alpha)

  if (!is.null(Z_query)) {
    grid_band <- simultaneous_band(do.call(cbind, lapply(res, `[[`, "root_grid")),
                                   tau_grid, alpha)
    bands$grid_lb <- grid_band$hb_lb
    bands$grid_ub <- grid_band$hb_ub
    bands$grid_draws <- grid_band$draws
  }

  bands
}

#' Half-sample bootstrap for a whole-sample (OOB) causal forest
#'
#' @param nuisances an object carrying vector Y.hat.cf / W.hat: run_causal_forest()'s
#'   result, the Y.hat/W.hat grf itself cross-fit on the full sample. Holding
#'   those fixed keeps the causal forest under the same "only the final-stage
#'   forest is refit" contract as every other arm - letting grf re-cross-fit on
#'   each half sample would put nuisance variability into this one arm's band
#'   and nobody else's.
#' @param fold_indices,fold_list accepted and ignored, see rf_oob_half_boot
#' @param Z_query,tau_grid optional covariate-grid points and the full-sample
#'   causal forest's prediction there, see rf_oob_half_boot
#' @param ipw optional length-n weights, see rf_oob_half_boot
cf_oob_half_boot <- function(X, Y, W, nuisances, tau, CI_boot = 200, CI_sf = 0.5,
                             alpha = 0.05, fold_indices = NULL, fold_list = NULL,
                             Z_query = NULL, tau_grid = NULL, ipw = NULL) {

  n_obs <- nrow(X)
  Y.hat <- nuisances$Y.hat.cf
  W.hat <- nuisances$W.hat
  stopifnot(is.vector(Y.hat), is.vector(W.hat))
  stopifnot(is.null(Z_query) == is.null(tau_grid))

  res <- future_map(seq_len(CI_boot), function(b) {
    keep <- oob_half_sample(n_obs)
    half_cf <- causal_forest(X[keep, ], Y[keep], W[keep],
                             Y.hat[keep], W.hat[keep], sample.fraction = CI_sf,
                             sample.weights = ipw[keep])
    out <- list(root = tau - oob_half_predict(half_cf, X, keep), keep = keep)
    if (!is.null(Z_query)) {
      out$root_grid <- tau_grid - predict(half_cf, newdata = Z_query)$predictions
    }
    out
  }, .options = furrr_options(seed = TRUE))

  bands <- oob_bands(do.call(cbind, lapply(res, `[[`, "root")),
                     do.call(cbind, lapply(res, `[[`, "keep")),
                     tau, alpha)

  if (!is.null(Z_query)) {
    grid_band <- simultaneous_band(do.call(cbind, lapply(res, `[[`, "root_grid")),
                                   tau_grid, alpha)
    bands$grid_lb <- grid_band$hb_lb
    bands$grid_ub <- grid_band$hb_ub
    bands$grid_draws <- grid_band$draws
  }

  bands
}

# ---- pooling bootstrap intervals across multiple imputations ----------------

#' Combine half-sample bootstrap intervals over multiply-imputed datasets
#'
#' Used by the multiple_imputation rows of missing/. Three strategies are
#' computed side by side so they can be compared:
#'   *_pooled  empirical quantiles of the bootstrap replicates stacked across
#'             imputations
#'   *_mib     Rubin-style: within + between variance, critical value averaged
#'             over the per-imputation maxima
#'   *_hybrid  one variance and one critical value from the stacked draws
#'
#' `alpha` is an argument here. In the original it was a free variable read from
#' the global environment, which happened to work only because the analysis
#' script defined `alpha` at top level - the function would have silently used
#' the wrong level, or failed, in any other caller.
#'
#' The pooled strategy takes quantiles of signed replicates, so it splits alpha
#' across the tails (alpha/2, 1 - alpha/2). The mib and hybrid critical values
#' are quantiles of a maximum of absolute roots, so they use 1 - alpha - see
#' the note at the top of this file.
#'
#' @param res_list one per-imputation result from cate_methods()
#' @param model which model's estimates to pool
#' @param alpha two-sided level
#' @param grid FALSE pools the per-unit bands (tau, draws). TRUE pools the
#'   query-grid bands (tau_grid, grid_draws) and returns only
#'   grid_lb_<strategy> / grid_ub_<strategy>
combine_mi_ci <- function(res_list, model, alpha = 0.05, grid = FALSE) {
  res <- list()
  tau_f <- if (grid) "tau_grid" else "tau"
  draws_f <- if (grid) "grid_draws" else "draws"

  tau_mat <- do.call(cbind, lapply(res_list, function(x) x[[model]][[tau_f]]))
  tau <- rowMeans(tau_mat)
  res[[tau_f]] <- tau

  # causal-forest variance estimates, where the model produced them
  var_mat <- if (grid) NULL else {
    do.call(cbind, lapply(res_list, function(x) x[[model]][["variance"]]))
  }
  if (!is.null(var_mat)) {
    res$cf_variance <- rowMeans(var_mat) +
      (1 + 1 / length(res_list)) * apply(tau_mat, 1, var)
  }

  # --- pooled: stack the bootstrap estimates themselves and take quantiles
  tau_bs_mat <- do.call(cbind, lapply(res_list, function(x) {
    x[[model]][[tau_f]] - x[[model]][[draws_f]]
  }))
  res$lb_pooled <- apply(tau_bs_mat, 1, quantile, probs = (alpha / 2))
  res$ub_pooled <- apply(tau_bs_mat, 1, quantile, probs = 1 - (alpha / 2))

  # --- mib: Rubin's rules on the bootstrap variances
  mi_b_list <- lapply(res_list, function(x) {
    draws <- x[[model]][[draws_f]]
    lambda_hat <- apply(draws, 1, var)
    draws_norm <- abs(draws) / sqrt(lambda_hat)
    col_max <- apply(draws_norm, 2, max)
    list(lambda_hat = lambda_hat, col_max = col_max,
         S_star = quantile(col_max, 1 - (alpha)))
  })

  lambda_mat <- do.call(cbind, lapply(mi_b_list, `[[`, "lambda_hat"))
  tot_var <- rowMeans(lambda_mat) +
    (1 + 1 / length(res_list)) * apply(tau_mat, 1, var)

  col_max_vec <- do.call(cbind, lapply(mi_b_list, `[[`, "col_max"))
  S_star <- quantile(col_max_vec, 1 - alpha)

  margin <- sqrt(tot_var) * S_star
  res$lb_mib <- tau - margin
  res$ub_mib <- tau + margin

  # --- hybrid: one variance and one critical value from the stacked draws
  draws_mat <- do.call(cbind, lapply(res_list, function(x) x[[model]][[draws_f]]))
  lambda_hat <- apply(draws_mat, 1, var)
  draws_norm <- abs(draws_mat) / sqrt(lambda_hat)
  col_max <- apply(draws_norm, 2, max)
  S_star <- quantile(col_max, 1 - alpha)

  # Same margin as the other two strategies and simultaneous_band(); not
  # sqrt(lambda_hat * S_star), which roots the critical value and halves the band.
  margin <- sqrt(lambda_hat) * S_star
  res$lb_hybrid <- tau - margin
  res$ub_hybrid <- tau + margin

  if (grid) {
    res <- res[grepl("^(lb|ub)_", names(res))]
    names(res) <- paste0("grid_", names(res))
  }
  res
}

# ---- sample.fraction calibration --------------------------------------------

#' Choose the sample.fraction that gets the bootstrap closest to nominal coverage
#'
#' Outcome-agnostic despite having lived in a file called cts_ci_sf_calibration.R;
#' the binary calibration study already sourced it.
#'
#' Coverage is measured against `tau.hat` as a plug-in truth: pseudo-outcome
#' residuals are resampled whole-sample (nuisance_rf's po is a single OOB
#' vector - see R/cate_models.R), tau is
#' re-estimated with stage2_whole_rf, and the interval is asked whether it
#' covers the original estimate. Calibrates against rf_oob_half_boot.
#'
#' @param nuisances_rf output of R/cate_models.R::nuisance_rf() - only $po is used
find_optimal_sf <- function(X, Y, W, nuisances_rf, tau.hat,
                            sf_grid = seq(0.05, 0.5, 0.05), n_sim = 50,
                            CI_boot = 100, alpha = 0.05, verbose = TRUE) {

  n_obs <- length(tau.hat)
  target <- 1 - alpha

  po_residuals <- nuisances_rf$po - tau.hat

  if (verbose) cat("Calibrating sample.fraction across", length(sf_grid),
                   "values,", n_sim, "simulations each...\n")

  # sequential outer loop - stage2_whole_rf and rf_oob_half_boot already use the workers
  results_by_sf <- lapply(sf_grid, function(sf) {

    if (verbose) cat(" sf =", sf, "\n")

    sim_results <- lapply(seq_len(n_sim), function(b) {

      po_sim <- tau.hat + sample(po_residuals, size = n_obs, replace = TRUE)

      tau.hat_sim <- stage2_whole_rf(X, po_sim)$tau

      boot_res <- rf_oob_half_boot(
        X = X, Y = Y, W = W, po = po_sim, tau = tau.hat_sim,
        CI_boot = CI_boot, CI_sf = sf, alpha = alpha
      )

      list(coverage = mean(tau.hat >= boot_res$hb_lb & tau.hat <= boot_res$hb_ub),
           ci_width = mean(boot_res$hb_ub - boot_res$hb_lb))
    })

    coverage_vec <- sapply(sim_results, `[[`, "coverage")
    width_vec <- sapply(sim_results, `[[`, "ci_width")

    list(sf = sf,
         mean_coverage = mean(coverage_vec),
         sd_coverage = sd(coverage_vec),
         mean_ci_width = mean(width_vec))
  })

  coverage_curve <- dplyr::bind_rows(lapply(results_by_sf, as.data.frame))

  optimal_idx <- which.min(abs(coverage_curve$mean_coverage - target))
  optimal_sf <- coverage_curve$sf[optimal_idx]

  if (verbose) {
    cat("Optimal sf:", optimal_sf,
        "(mean coverage:", round(coverage_curve$mean_coverage[optimal_idx], 3), ")\n")
  }

  list(optimal_sf = optimal_sf, coverage_curve = coverage_curve, n_sim = n_sim)
}

#' DR-RF half-sample band at a data-chosen sample.fraction
#'
#' find_optimal_sf() picks the sf whose band covers the plug-in truth `tau` at
#' 1 - alpha; the band is then rebuilt on the data at that sf.
#'
#' @param nuisances_rf cate_methods()'s $nuisances_rf (only $po is used)
#' @param tau,tau_grid the DR-RF fit's CATE at the sample and at Z_query
#' @param Z_query optional query-grid covariates (matrix), with tau_grid
#' @return rf_oob_half_boot()'s band, plus optimal_sf and coverage_curve
adaptive_sf_band <- function(X, Y, W, nuisances_rf, tau, tau_grid = NULL,
                             Z_query = NULL, alpha = 0.05, CI_boot = 200) {
  cal <- find_optimal_sf(X, Y, W, nuisances_rf, tau, alpha = alpha)
  band <- rf_oob_half_boot(X, Y, W, nuisances_rf$po, tau, CI_boot = CI_boot,
                           CI_sf = cal$optimal_sf, alpha = alpha,
                           Z_query = Z_query, tau_grid = tau_grid)
  c(band, list(optimal_sf = cal$optimal_sf, coverage_curve = cal$coverage_curve))
}
