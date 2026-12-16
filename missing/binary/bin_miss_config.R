##########
# title: missing-covariate binary study - the one parameter grid
##########
# As missing/continuous/cts_miss_config.R, and under the same rules.

library(here)
source(here("R", "pipeline.R"))

# shared by the analysis and metrics scripts
N_TEST  <- 1000   # fully observed test units per run
CI_RUNS <- 100    # runs 1..CI_RUNS also get bootstrap intervals
CI_BOOT <- 200    # half-sample bootstrap draws
CI_SF   <- 0.5    # half-sample forests' sample.fraction
ALPHA   <- 0.05

study <- study_config(
  name     = "missing/binary",
  prefix   = "bin_miss",
  # MISS_RES_PATH: tests/pilot_miss.sh writes its pilot runs elsewhere
  res_path = Sys.getenv("MISS_RES_PATH",
                        file.path(dirname(here()), "results", "missing", "binary")),
  grid        = missing_grid(CI_RUNS),
  path_cols   = c("scenario", "n", "type", "prop", "mechanism", "method"),
  n_sims      = 500,
  failed_file = here("missing", "binary", "jobscripts", "failed_ids.txt")
)
