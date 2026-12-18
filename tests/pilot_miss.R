##########
# title: pilot for the missing-data jobscripts' cpu / walltime / mem requests
##########
# Rscript tests/pilot_miss.R ids <binary|continuous>
#   Locally, not on the login node. Writes tests/pilot_ids_<outcome>.txt: 2 grid
#   rows per (shape, n), for tests/pilot_miss.sh to run.
# Rscript tests/pilot_miss.R summary <binary|continuous>
#   In an RStudio session or locally. Reads tests/pilot_out/<outcome>/*.csv.
#
# shape: ci_ = runs 1..CI_RUNS (intervals), pt_ = point estimates only;
# cd_mar = complete_data x MAR (adaptive sample.fraction), mi, single = the rest.
# With a fixed cpu cap the study takes sum(ncpus x walltime) / cap, so the
# setting to pick per shape is the one with the lowest cpu_h.

suppressPackageStartupMessages(library(here))

args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
outcome <- args[2]
stopifnot(mode %in% c("ids", "summary"), outcome %in% c("binary", "continuous"))
CAP <- 500   # the HPC's per-user concurrent cpu limit (RStudio sessions not counted)

prefix <- c(binary = "bin_miss", continuous = "cts_miss")[[outcome]]
suppressMessages(source(here("missing", outcome, paste0(prefix, "_config.R"))))

g <- study$grid
ci <- g$run <= CI_RUNS
kind <- ifelse(g$method == "multiple_imputation", "mi",
               ifelse(ci & g$method == "complete_data" & g$mechanism == "MAR",
                      "cd_mar", "single"))
g$shape <- paste0(ifelse(ci, "ci_", "pt_"), kind)
cell <- paste(g$shape, g$n)

if (mode == "ids") {
  set.seed(2026)
  ids <- sort(unlist(lapply(split(seq_len(nrow(g)), cell),
                            function(x) x[sample.int(length(x), 2)])))
  stopifnot(all(table(cell[ids]) == 2), setequal(cell[ids], cell))
  out <- here("tests", paste0("pilot_ids_", outcome, ".txt"))
  writeLines(as.character(ids), out)
  cat(length(ids), " rows -> ", out, "  (qsub -J 1-", length(ids), ")\n", sep = "")
  print(table(g$shape[ids], g$n[ids]))
}

if (mode == "summary") {
  files <- list.files(here("tests", "pilot_out", outcome), "\\.csv$",
                      full.names = TRUE)
  if (!length(files)) stop("no CSVs in tests/pilot_out/", outcome)
  d <- do.call(rbind, lapply(files, read.csv))
  d$setting <- sprintf("c%d w%d t%d", d$ncpus, d$workers, d$threads)

  failed <- d[d$status != 0, ]
  if (nrow(failed)) {
    cat("Failed subjobs (not in the tables):\n")
    print(failed[, c("idx", "setting", "status", "wall_s")])
  }
  d <- d[d$status == 0, ]
  d$shape <- g$shape[d$idx]
  d$n <- g$n[d$idx]
  d$job_s <- d$setup_s + d$wall_s                 # what a real subjob takes
  d$cpu_s <- d$ncpus * d$job_s
  d$startup_frac <- (d$setup_s + d$load_s) / d$job_s
  d$mem_gb <- d$mem_kb / 2^20

  # per (shape, n, setting); mean for the projection, max for the request
  a <- aggregate(cbind(job_s, cpu_s, startup_frac) ~ shape + n + setting, d, mean)
  a$max_job_s <- aggregate(job_s ~ shape + n + setting, d, max)$job_s
  a$max_mem_gb <- aggregate(mem_gb ~ shape + n + setting, d, max,
                            na.action = na.pass)$mem_gb
  a$pilot_rows <- aggregate(idx ~ shape + n + setting, d, length)$idx
  a$grid_rows <- as.vector(table(cell)[paste(a$shape, a$n)])
  a$cpu_h <- a$grid_rows * a$cpu_s / 3600
  a <- a[order(a$shape, a$n, a$setting), ]
  cat("\nPer (shape, n, setting) - seconds are means unless max_:\n")
  print(format(a, digits = 3), row.names = FALSE)

  # totals per shape x setting, flagging any n the pilot did not cover
  n_cells <- tapply(g$n, g$shape, function(x) length(unique(x)))
  tot <- aggregate(cbind(cpu_h, grid_rows) ~ shape + setting, a, sum)
  tot$n_covered <- paste0(aggregate(n ~ shape + setting, a, length)$n, "/",
                          n_cells[tot$shape])
  tot$hours_at_cap <- tot$cpu_h / CAP
  cat("\nProjected totals (hours_at_cap = cpu_h /", CAP, "):\n")
  print(format(tot, digits = 3), row.names = FALSE)
}
