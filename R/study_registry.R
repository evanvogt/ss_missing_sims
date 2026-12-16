##########
# title: registry of every simulation study
##########
# One row per study: a display name and its config file, relative to the repo
# root. Sourced by check_all.R and tests/run_tests.R (jobscript ranges against
# each grid). To add a study, add a row; to retire one, delete it.

study_registry <- data.frame(
  study_name  = c(
    "missing/continuous",
    "missing/binary"
  ),
  config_path = c(
    "missing/continuous/cts_miss_config.R",
    "missing/binary/bin_miss_config.R"
  ),
  stringsAsFactors = FALSE
)
