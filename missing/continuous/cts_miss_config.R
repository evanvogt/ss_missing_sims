##########
# title: missing-covariate continuous study - the one parameter grid
##########
# Every script reads the grid from here. The grid is never filtered after
# construction: to run a subset, select indices with grid_indices() so row
# numbers keep their meaning. The rows are the blocks of missing_grid()
# (R/pipeline.R); "complete_data" is the reference arm, with no missingness
# introduced, that the other methods are scored against.

library(here)
source(here("R", "pipeline.R"))

# shared by the analysis and metrics scripts
N_TEST  <- 1000   # fully observed test units per run
CI_RUNS <- 100    # runs 1..CI_RUNS also get bootstrap intervals
CI_BOOT <- 200    # half-sample bootstrap draws
CI_SF   <- 0.5    # half-sample forests' sample.fraction
ALPHA   <- 0.05

study <- study_config(
  name     = "missing/continuous",
  prefix   = "cts_miss",
  # MISS_RES_PATH: tests/pilot_miss.sh writes its pilot runs elsewhere
  res_path = Sys.getenv("MISS_RES_PATH",
                        file.path(dirname(here()), "results", "missing", "continuous")),
  grid        = missing_grid(CI_RUNS),
  path_cols   = c("scenario", "n", "type", "prop", "mechanism", "method"),
  n_sims      = 500,
  failed_file = here("missing", "continuous", "jobscripts", "failed_ids.txt")
)
