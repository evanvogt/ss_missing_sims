##########
# title: shared helpers for the thesis LaTeX tables
##########
# The table counterpart of R/figures.R: presentation only. Each table script
# keeps its own paths, filters and choice of columns, and summarises with
# R/figures.R's summarise_metrics(), so a table cell and a figure's error bar
# come from the same mean and MCSE.
#
# Output is booktabs LaTeX from kableExtra. The document needs
#   \usepackage{booktabs, longtable, pdflscape, array}

library(dplyr)
library(tidyr)
library(kableExtra)

#' Format a mean and its Monte Carlo SE into one cell, "0.012 (0.003)"
#'
#' Both are rounded to `digits` decimals. Minus signs are typeset as `$-$`
#' (a hyphen otherwise), and a value that rounds to zero loses its sign, so no
#' "-0.000". A missing mean (an undefined metric, e.g. correlation in the null
#' scenario) gives an em dash; a missing MCSE (one non-NA run) gives the mean
#' alone.
fmt_mcse <- function(mean, mcse, digits) {
  case_when(
    is.na(mean) ~ "---",
    is.na(mcse) ~ fmt_num(mean, digits),
    TRUE ~ paste0(fmt_num(mean, digits), " (", fmt_num(mcse, digits), ")")
  )
}

#' A mean alone, as fmt_mcse() prints it: `digits` decimals, `$-$` for minus,
#' no "-0.000", an em dash for a missing value. For tables that give the MCSEs
#' once in the caption (mcse_note()).
fmt_num <- function(x, digits) {
  r <- round(x, digits)
  r[!is.na(r) & r == 0] <- 0
  out <- sub("^-", "$-$", formatC(r, format = "f", digits = digits))
  ifelse(is.na(x), "---", out)
}

#' Runs per cell for a caption, read off the data rather than the design, so
#' failed runs show: "500", or "99--100" when cells differ
runs_per_cell <- function(metrics, group_cols = c("scenario", "n", "model")) {
  r <- range(count(metrics, across(all_of(group_cols)), name = "runs")$runs)
  if (r[1] == r[2]) as.character(r[1]) else paste0(r[1], "--", r[2])
}

#' Booktabs longtable with rows grouped two levels deep
#'
#' The outer level (`group`, e.g. scenario) is a bold header row (pack_rows).
#' The inner level (`block`, e.g. n) is `tab`'s first column, printed on the
#' first row of its block only, with \addlinespace between blocks.
#'
#' @param tab the displayed columns, sorted by group then block. The first two
#'   columns are row labels (left-aligned), the rest are cells (right-aligned)
#' @param col_names column headers, LaTeX, not escaped
#' @param group,block one value per row of `tab`; `group` a factor. `block`
#'   NULL: each row is its own block, so the first column is never blanked and
#'   no space separates the rows of a group
#' @param header_above optional spanning headers, as add_header_above() takes
#'   them, or a list of such vectors for several rows, the first nearest the
#'   column headers. Plain text only: add_header_above() strips one level of
#'   backslash even with escape = FALSE, so e.g. "\\%" comes out as a comment
#'   character
#' @param align column alignments, as kbl() takes them; NULL for the default,
#'   two left-aligned label columns then right-aligned cells
#' @param caption,label passed to kbl(); `label` gets knitr's "tab:" prefix
#' @param caption.short the list-of-tables entry, so the long caption (which
#'   explains the cells) stays out of it
#' @param font_size in pt
#' @param tabcolsep inter-column padding, narrower than LaTeX's 6pt default so
#'   wide tables fit. Set inside the table's own group, so it does not leak
#'   into the rest of the document. NULL leaves the document's own padding
#' @param landscape rotate onto a landscape page (pdflscape)
#' @return the LaTeX source, as a single string
grouped_longtable <- function(tab, col_names, group, block, header_above = NULL,
                              caption, label, caption.short = "", font_size = 8,
                              tabcolsep = "3pt", landscape = TRUE, align = NULL) {
  # a line space after the last row of each block, except the group's last
  # (pack_rows puts its own space before the next group's header). Added with
  # row_spec() after pack_rows(), which drops kbl()'s `linesep`.
  space_after <- integer()
  if (!is.null(block)) {
    key <- paste(group, block)
    tab[[1]] <- ifelse(duplicated(key), "", as.character(tab[[1]]))
    last <- length(key)
    new_block <- c(key[-1] != key[-last], FALSE)
    new_group <- c(group[-1] != group[-last], FALSE)
    space_after <- which(new_block & !new_group)
  }

  out <- kbl(
    tab,
    format = "latex",
    booktabs = TRUE,
    longtable = TRUE,
    escape = FALSE,
    col.names = col_names,
    align = if (is.null(align)) c("l", "l", rep("r", ncol(tab) - 2)) else align,
    linesep = "",
    caption = caption,
    caption.short = caption.short,
    label = label
  )
  if (!is.null(header_above)) {
    if (!is.list(header_above)) header_above <- list(header_above)
    for (h in header_above) out <- add_header_above(out, h, escape = FALSE)
  }
  # no indent under the group header: the bold header is enough, and the 1em
  # goes to the columns
  out <- pack_rows(out, index = table(droplevels(group)), escape = FALSE,
                   indent = FALSE)
  if (length(space_after) > 0) {
    out <- row_spec(out, space_after, extra_latex_after = "\\addlinespace")
  }
  out <- out %>%
    # later pages get "Table x: (continued)", not the whole caption again
    kable_styling(latex_options = "repeat_header", repeat_header_method = "replace",
                  font_size = font_size)
  if (landscape) out <- landscape(out)

  # kableExtra tags repeated rows with \vphantom{k} to tell them apart while it
  # edits them. Done editing, so drop the tags: in a cell they add a space.
  out <- gsub(" ?\\\\vphantom\\{[0-9]+\\}", "", out)
  # where row_spec() finds the row's text verbatim it leaves the row's own \\
  # after the inserted \addlinespace, an empty row that doubles the space
  out <- gsub("\\\\addlinespace\\\\\\\\", "\\\\addlinespace", out)

  if (is.null(tabcolsep)) return(paste0(out, "\n"))
  paste0("{\\setlength{\\tabcolsep}{", tabcolsep, "}\n", out, "\n}\n")
}

#' Wide table: rows grouped under a header, one column per (spanning header,
#' column) pair
#'
#' The appendix's compact layout. A cell is a single formatted string, so the
#' caller decides what goes in it (a mean alone, with the MCSEs given once in
#' the caption by mcse_note()). Rows are `group` headers (pack_rows) over
#' `row_cols`; columns are `col` (e.g. n) under up to two spanning levels.
#' A (row, column) pair with no cell prints as an em dash, and a row with no
#' defined cell at all is dropped.
#'
#' @param d tidy data frame: `group` (factor, display order), the `row_cols`,
#'   the `spans` and `col` (factors or characters, columns in level/sort
#'   order) and `cell` (character)
#' @param row_cols row label columns, left to right, optionally named by their
#'   header; their sort order is the row order
#' @param spans spanning header columns nearest the column headers first (so
#'   `c("metric", "mechanism")` puts mechanism on the top row). Plain text only
#'   (see grouped_longtable(): a backslash is eaten, so write two for one)
#' @param col the column header column
#' @param block TRUE: the first row label is a sub-block, printed once with
#'   space between blocks (grouped_longtable's `block`); FALSE: every row is its
#'   own block
#' @param ... passed to grouped_longtable(): caption, label, caption.short,
#'   font_size, tabcolsep, landscape
wide_table <- function(d, row_cols, spans = character(), col = "col",
                       block = FALSE, ...) {
  row_names <- if (is.null(names(row_cols))) row_cols else names(row_cols)
  row_cols <- unname(row_cols)
  key_cols <- c(rev(spans), col)
  specs <- d %>%
    distinct(across(all_of(key_cols))) %>%
    arrange(across(all_of(key_cols)))
  id <- function(x) do.call(paste, c(lapply(x[key_cols], as.character), sep = "\r"))
  specs$.id <- id(specs)
  d$.id <- id(d)

  wide <- d %>%
    select(group, all_of(row_cols), .id, cell) %>%
    pivot_wider(names_from = .id, values_from = cell) %>%
    arrange(group, across(all_of(row_cols)))
  cell_cols <- specs$.id
  wide[cell_cols] <- lapply(wide[cell_cols], function(x) coalesce(x, "---"))
  keep <- rowSums(sapply(wide[cell_cols], function(x) x != "---")) > 0
  wide <- wide[keep, ]

  tab <- bind_cols(
    wide %>% transmute(across(all_of(row_cols), as.character)),
    as_tibble(wide[cell_cols], .name_repair = "minimal")
  )
  header_above <- lapply(spans, function(s) {
    r <- rle(as.character(specs[[s]]))
    setNames(c(length(row_cols), r$lengths), c(" ", r$values))
  })

  grouped_longtable(
    tab,
    col_names = c(row_names, as.character(specs[[col]])),
    group = wide$group,
    block = if (block) as.character(wide[[row_cols[1]]]) else NULL,
    header_above = if (length(header_above) > 0) header_above,
    align = c(rep("l", length(row_cols)), rep("r", length(cell_cols))),
    ...
  )
}

#' Largest Monte Carlo SE of each metric, as caption text
#'
#' Replaces an SE in every cell (Morris, White & Crowther 2019 accept MCSEs
#' reported in summary when small against the differences discussed).
#'
#' @param summary output of summarise_metrics() with mcse_<stem> columns
#' @param stems named character vector: names are the stems, values the
#'   metric's name in the sentence
#' @param digits decimals per stem, recycled
#' @return e.g. "Monte Carlo SEs were at most 0.007 (bias), 0.011 (MSE)."
mcse_note <- function(summary, stems, digits = 3) {
  digits <- rep_len(digits, length(stems))
  worst <- vapply(seq_along(stems), function(i) {
    mcse_cap(summary[[paste0("mcse_", names(stems)[i])]], digits[i])
  }, character(1))
  paste0("Monte Carlo SEs were at most ",
         paste0(worst, " (", unname(stems), ")", collapse = ", "), ".")
}

#' The largest of `x`, rounded up to `digits` decimals so "at most" holds in
#' the displayed digits, as text
mcse_cap <- function(x, digits = 3) {
  formatC(ceiling(max(x, na.rm = TRUE) * 10^digits - 1e-9) / 10^digits,
          format = "f", digits = digits)
}

#' Largest binomial Monte Carlo SE of a rejection rate or 0/1 coverage, as
#' caption text
#'
#' sqrt(p(1 - p) / R) follows from the estimate, so it is at most 0.5 /
#' sqrt(R). `runs` is the number of runs (a vector for several cell sizes).
binom_mcse_note <- function(runs, what = "Monte Carlo SE") {
  runs <- sort(unique(runs))
  paste0(
    what, " $= \\sqrt{p(1-p)/R}$ for an estimate $p$ over $R$ runs: ",
    "at most ",
    paste0(formatC(0.5 / sqrt(runs), format = "f", digits = 3), " for $R = ",
           runs, "$", collapse = " and "),
    "."
  )
}
