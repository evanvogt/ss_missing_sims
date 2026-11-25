##########
# title: registry of every simulation study
##########
# One row per study: a display name and its config file, relative to the repo
# root. Sourced by check_all.R and tests/run_tests.R (jobscript ranges against
# each grid). To add a study, add a row; to retire one, delete it.

study_registry <- data.frame(
  study_name  = c(
    "missing/continuous",
    "missing/binary",
    "missing/ci_example",
    "correlated/continuous",
    "correlated/binary",
    "correlated/confidence_intervals/continuous",
    "correlated/confidence_intervals/binary",
    "correlated/confidence_intervals/optimal_sf (cts)",
    "correlated/binary/snr"
  ),
  config_path = c(
    "missing/continuous/cts_miss_config.R",
    "missing/binary/bin_miss_config.R",
    "missing/ci_example/cts_miss_ci_config.R",
    "sample_size/continuous/cts_corr_config.R",
    "sample_size/binary/bin_corr_config.R",
    "sample_size/confidence_intervals/continuous/cts_corr_ci_config.R",
    "sample_size/confidence_intervals/binary/bin_corr_ci_config.R",
    "sample_size/confidence_intervals/optimal_sf/cts_corr_ci_sf_config.R",
    "sample_size/snr/bin_snr_config.R"
  ),
  stringsAsFactors = FALSE
)
