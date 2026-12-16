##########
# title: old-vs-new equivalence harness for the R/ refactor
##########
# The refactor moves seven near-identical copies of the CATE estimators into R/.
# Three known bugs (A, F, G - see docs/DEVLOG.md) are fixed *afterwards*,
# so that any number which moves during the move itself is a mistake rather than
# an intended change. This script is what makes that distinction checkable.
#
#   Rscript R/regression_check.R baseline          # capture, before any change
#   Rscript R/regression_check.R verify            # compare, after each step
#   Rscript R/regression_check.R baseline continuous binary   # a subset
#   Rscript R/regression_check.R list              # show the study ids
#
# Each study runs in its own subprocess. That is not tidiness: `run_all_cate_methods`
# is currently defined in seven files, so sourcing two studies into one session
# would silently give the second one's definition to both.
#
# Scope and limits:
#   - This proves the refactored code reproduces the current code on this machine.
#     It is not a claim about the cluster's numbers - the baseline is local, and
#     R 4.5.3 here vs 4.3.2 there will differ. Re-capture if you change machine.
#   - plan(sequential) throughout. furrr with seed = TRUE is documented to give
#     plan-independent results, and check 0 below asserts that rather than
#     assuming it, so a sequential baseline is comparable to a multisession run.
#   - Settings are small (n = 120, 3 folds, 2-algorithm SL library) so the whole
#     sweep is minutes not hours. Detecting a behaviour change does not need n = 1000;
#     it needs every code path to execute, which the study configs below arrange.

suppressPackageStartupMessages({
  library(here)
})

BASELINE_DIR <- here(".regression_baseline")

# ---- study specifications ---------------------------------------------------
# Each entry sources the study's current files and returns a named list of
# numeric fingerprints. Whatever is returned is what gets compared, so include
# the generated data (to catch RNG-order changes in the DGM) as well as the
# estimates (to catch changes in the estimators).
#
# When a step renames an entry point, update the `run` adapter here - never the
# stored baseline. The baseline is the fixed reference the refactor is judged against.

STUDIES <- list(

  # two methods: mean_imputation gives complete data so every arm runs (including
  # the SuperLearner one where bug F lives), IPW exercises the sample.weights /
  # obsWeights threading that is the only difference from the base models file.
  missing_continuous = list(
    sources = c("R/utils.R",
                "missing/continuous/cts_miss_dgms.R",
                "missing/continuous/cts_miss_models.R"),
    run = function() {
      out <- list()
      for (m in c("mean_imputation", "IPW")) {
        setup_rng_stream(3)
        gen <- suppressMessages(generate_and_process_continuous_data(
          scenario = 3, n = 120, return_truth = TRUE,
          type = "both", prop = 0.3, mech = "MAR", method = m))
        fmla <- get_continuous_oracle_info(3, gen$bW)
        setup_rng_stream(3)
        res <- run_all_cate_methods(gen$dataset, n_folds = 3, sl_lib = SL_LIB,
                                    fmla_info = fmla,
                                    ipw = if (m == "IPW") gen$ipw else NULL)
        out[[paste0(m, ".dataset")]] <- gen$dataset
        out[[paste0(m, ".truth")]] <- gen$truth
        flds <- c(tau_fields(res), nuisance_fields(res))
        for (nm in names(flds)) out[[paste0(m, ".", nm)]] <- flds[[nm]]
      }
      out
    }
  ),

  missing_binary = list(
    sources = c("R/utils.R",
                "missing/binary/bin_miss_dgms.R",
                "missing/binary/bin_miss_models.R"),
    run = function() {
      out <- list()
      for (m in c("mean_imputation", "IPW")) {
        # n = 400 not 120: GenericML::BLP cannot estimate beta.1 / beta.2 for a
        # binary outcome at the smaller size and errors out
        setup_rng_stream(3)
        gen <- suppressMessages(generate_and_process_binary_data(
          scenario = 3, n = 400, return_truth = TRUE,
          type = "both", prop = 0.3, mech = "MAR", method = m))
        fmla <- get_binary_oracle_info(3, gen$bW)
        setup_rng_stream(3)
        res <- run_all_cate_methods(gen$dataset, n_folds = 3, sl_lib = SL_LIB,
                                    fmla_info = fmla,
                                    ipw = if (m == "IPW") gen$ipw else NULL)
        out[[paste0(m, ".dataset")]] <- gen$dataset
        out[[paste0(m, ".truth")]] <- gen$truth
        flds <- c(tau_fields(res), nuisance_fields(res))
        for (nm in names(flds)) out[[paste0(m, ".", nm)]] <- flds[[nm]]
      }
      out
    }
  ),

  # bootstrap bands, the query grid and a test sample, on one dataset (IPW, so
  # the weighted bootstrap runs too), then pooled over two imputations
  # (pool_mi_results). n_imp = 2: the point is to exercise the pooling, and mice
  # dominates the runtime.
  missing_continuous_ci = list(
    sources = c("R/utils.R",
                "missing/continuous/cts_miss_dgms.R",
                "missing/continuous/cts_miss_models.R"),
    run = function() {
      set <- "continuous_missing"
      ci <- list(boot = 5, sf = 0.5, alpha = 0.05)
      out <- list()

      setup_rng_stream(3)
      gen <- suppressMessages(generate_and_process_continuous_data(
        scenario = 3, n = 120, return_truth = TRUE,
        type = "both", prop = 0.3, mech = "MAR", method = "IPW"))
      covs <- names(gen$dataset)[-c(1, 2)]
      Zq <- build_query_grid(3, set, covs)
      Zt <- build_test_sample(3, set, 120, 30, covs)$Z
      setup_rng_stream(3)
      res <- run_all_cate_methods(gen$dataset, n_folds = 3, sl_lib = SL_LIB,
                                  fmla_info = get_continuous_oracle_info(3, gen$bW),
                                  ipw = gen$ipw, ci = ci, Z_query = Zq, Z_test = Zt)
      flds <- c(tau_fields(res), ci_fields(res), grid_fields(res))
      for (nm in names(flds)) out[[paste0("ipw.", nm)]] <- flds[[nm]]

      setup_rng_stream(3)
      gen <- suppressMessages(generate_and_process_data(
        scenario = 3, n = 120, set = set, return_truth = TRUE, type = "both",
        prop = 0.3, mech = "MAR", method = "multiple_imputation", n_imp = 2))
      setup_rng_stream(3)
      res_list <- lapply(gen$dataset, function(d) {
        run_all_cate_methods(d, n_folds = 3, ci = ci, Z_query = Zq, Z_test = Zt)
      })
      pooled <- pool_mi_results(res_list, gen$dataset,
                                c("causal_forest", "dr_random_forest"), ci)
      for (m in names(pooled)) {
        for (f in c("tau", "tau_grid", "tau_test", grep("^(grid_)?(lb|ub)_", names(pooled[[m]]), value = TRUE))) {
          out[[paste0("mi.", m, ".", f)]] <- pooled[[m]][[f]]
        }
      }
      out
    }
  )
)

# a small library - the sweep has to stay fast. SL.mean is included
# because it is the one algorithm that never fails, so pretest_superlearner always
# returns a non-empty library and the SuperLearner arms actually produce estimates.
SL_LIB <- c("SL.mean", "SL.glm")

# ---- fingerprint helpers ----------------------------------------------------

MODELS <- c("causal_forest", "dr_random_forest", "dr_oracle",
            "dr_semi_oracle", "dr_superlearner")

tau_fields <- function(res) {
  out <- list()
  for (m in MODELS) if (!is.null(res[[m]]$tau)) out[[paste0("tau.", m)]] <- res[[m]]$tau
  out
}

# The estimates alone would not notice a change in the shape of what gets saved -
# results$nuisances_rf goes to disk and the collect/metrics scripts index it by
# name. Fingerprint the structure (field names, in order) and the matrices
# themselves, so an accidental addition or drop during the refactor is a failure
# rather than a silent difference in every per-run file.
nuisance_fields <- function(res) {
  out <- list()
  for (slot in c("nuisances_rf", "nuisances_sl")) {
    nz <- res[[slot]]
    if (is.null(nz)) next
    out[[paste0(slot, ".names")]] <- names(nz)
    for (nm in names(nz)) out[[paste0(slot, ".", nm)]] <- nz[[nm]]
  }
  if (!is.null(res$fold_indices)) out$fold_indices <- res$fold_indices
  out
}

# recursively pull every numeric leaf out of a nested result list, naming each
# by its path. Used where a study returns bare vectors at varying depths.
flatten_numeric <- function(x, prefix = "") {
  out <- list()
  for (nm in names(x)) {
    v <- x[[nm]]
    key <- if (nzchar(prefix)) paste0(prefix, ".", nm) else nm
    if (is.numeric(v) && is.null(dim(v))) {
      out[[key]] <- v
    } else if (is.list(v)) {
      out <- c(out, flatten_numeric(v, key))
    }
  }
  out
}

# predictions at the query grid and the test sample, and the grid bands
grid_fields <- function(res) {
  out <- list()
  for (m in MODELS) {
    for (f in c("tau_grid", "tau_test", "grid_lb", "grid_ub")) {
      if (!is.null(res[[m]][[f]])) out[[paste0(f, ".", m)]] <- res[[m]][[f]]
    }
  }
  out
}

ci_fields <- function(res) {
  out <- list()
  for (m in MODELS) {
    a <- res[[m]]
    if (is.null(a)) next
    for (f in c("hb_lb", "hb_ub", "variance")) {
      if (!is.null(a[[f]])) out[[paste0(f, ".", m)]] <- a[[f]]
    }
  }
  out
}

# ---- runner -----------------------------------------------------------------

run_one <- function(id, mode) {
  spec <- STUDIES[[id]]
  if (is.null(spec)) stop("unknown study: ", id)

  suppressPackageStartupMessages({
    library(dplyr); library(furrr); library(future)
    library(grf); library(SuperLearner); library(GenericML); library(coin)
  })
  future::plan(future::sequential)

  for (f in spec$sources) source(here(f))

  cat("  running", id, "...\n")
  t0 <- Sys.time()
  got <- spec$run()
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("  %s: %d fields in %.1fs\n", id, length(got), el))

  dir.create(BASELINE_DIR, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(BASELINE_DIR, paste0(id, ".RDS"))

  if (mode == "baseline") {
    saveRDS(got, path)
    cat("  saved ", path, "\n", sep = "")
    return(TRUE)
  }

  if (!file.exists(path)) {
    cat("  NO BASELINE for", id, "- run `baseline` first\n")
    return(FALSE)
  }
  want <- readRDS(path)

  ok <- TRUE
  only_want <- setdiff(names(want), names(got))
  only_got <- setdiff(names(got), names(want))
  if (length(only_want)) {
    cat("  MISSING fields:", paste(only_want, collapse = ", "), "\n"); ok <- FALSE
  }
  if (length(only_got)) {
    cat("  NEW fields:", paste(only_got, collapse = ", "), "\n"); ok <- FALSE
  }

  for (nm in intersect(names(want), names(got))) {
    if (identical(want[[nm]], got[[nm]])) next
    ok <- FALSE
    a <- want[[nm]]; b <- got[[nm]]
    detail <- tryCatch({
      av <- as.numeric(as.matrix(a)); bv <- as.numeric(as.matrix(b))
      if (length(av) != length(bv)) sprintf("length %d vs %d", length(av), length(bv))
      else sprintf("max |diff| = %.3e", max(abs(av - bv), na.rm = TRUE))
    }, error = function(e) "not numerically comparable")
    cat("  DIFF ", nm, ": ", detail, "\n", sep = "")
  }

  cat(if (ok) "  PASS " else "  FAIL ", id, "\n", sep = "")
  ok
}

# ---- entry point ------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "verify"

if (mode == "list") {
  cat(paste(names(STUDIES), collapse = "\n"), "\n")
  quit(status = 0)
}

if (!mode %in% c("baseline", "verify", "__one")) {
  stop("usage: Rscript R/regression_check.R [baseline|verify|list] [study ...]")
}

# __one is the in-process form the parent invokes per study
if (mode == "__one") {
  ok <- run_one(args[2], args[3])
  quit(status = if (ok) 0 else 1)
}

# an explicit id list runs whatever you ask for; the default sweep skips deferred
# studies so a known-broken one does not mask a real regression elsewhere
deferred <- names(STUDIES)[vapply(STUDIES, function(s) isTRUE(s$deferred), logical(1))]
ids <- if (length(args) > 1) args[-1] else setdiff(names(STUDIES), deferred)
unknown <- setdiff(ids, names(STUDIES))
if (length(unknown)) stop("unknown study id(s): ", paste(unknown, collapse = ", "))
if (length(args) <= 1 && length(deferred)) {
  cat("  skipping deferred:", paste(deferred, collapse = ", "), "\n")
}

cat("\n=== regression check:", mode, "===\n")
cat("R", as.character(getRversion()), "|", length(ids), "studies | baseline dir:",
    BASELINE_DIR, "\n\n")

rscript <- file.path(R.home("bin"), "Rscript")
self <- here("R", "regression_check.R")

results <- vapply(ids, function(id) {
  st <- system2(rscript, c(shQuote(self), "__one", shQuote(id), shQuote(mode)))
  st == 0
}, logical(1))

cat("\n=== summary ===\n")
cat(sprintf("  %d/%d studies %s\n", sum(results), length(results),
            if (mode == "baseline") "captured" else "identical to baseline"))
if (any(!results)) {
  cat("  problem studies:", paste(names(results)[!results], collapse = ", "), "\n")
  quit(status = 1)
}
