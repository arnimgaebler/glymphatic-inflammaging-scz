# -----------------------------------------------------------------------------
# R/results_export.R
# Purpose : Write the numerical results behind each figure as CSV tables in a
#           common long format (columns: quantity, term, value), so that the
#           numbers can be inspected and compared without opening R.
# -----------------------------------------------------------------------------

#' Make factor labels file-friendly (line breaks -> spaces)
#' @param x Character vector.
#' @return Character vector.
clean_term <- function(x) gsub("[[:space:]]+", " ", gsub("\n", " ", as.character(x)))

#' Rename model terms for display (terms not in the map are kept)
#' @param term Character vector of model term names.
#' @param map Named character vector: names = model terms, values = display names.
#' @return Character vector.
rename_terms <- function(term, map) {
  out <- unname(map[term])
  ifelse(is.na(out), term, out)
}

#' Long-format rows for one quantity
#' @param quantity Name of the quantity (e.g. "coef").
#' @param values Numeric vector.
#' @param terms Labels (defaults to names(values)).
#' @return data.frame(quantity, term, value) or NULL.
result_rows <- function(quantity, values, terms = names(values)) {
  if (length(values) == 0) return(NULL)
  if (is.null(terms)) terms <- rep("", length(values))
  data.frame(quantity = quantity, term = clean_term(terms),
             value = as.numeric(values), stringsAsFactors = FALSE)
}

#' Write a list of result_rows() blocks to <output_dir>/tables/<file>
#' @param rows List of data.frames.
#' @param file File name.
#' @param cfg Configuration list.
write_result_table <- function(rows, file, cfg) {
  out <- do.call(rbind, rows)
  path <- file.path(cfg$output_dir, "tables", file)
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  write.csv(out, path, row.names = FALSE)
  invisible(path)
}

#' Export the results of a three-group comparison
#' @param file Output file name.
#' @param model Fitted model.
#' @param p_group p-value of the overall group effect.
#' @param posthoc Result of dunnett_lm() or emm_contrasts_vs_control().
#' @param summ Result of group_summary().
#' @param cfg Configuration list.
export_group_comparison <- function(file, model, p_group, posthoc, summ, cfg) {
  levels_all <- as.character(summ[[1]])
  treats <- levels_all[-1]
  rows <- list(
    result_rows("coef", coef(model)),
    result_rows("p_group", p_group, "group"),
    result_rows("contrast_p_adjusted_one_sided", posthoc$p_adjusted, treats),
    result_rows("group_n", summ$n, levels_all),
    result_rows("group_mean", summ$mean, levels_all),
    result_rows("group_ci_low", summ$ci_low, levels_all),
    result_rows("group_ci_high", summ$ci_high, levels_all),
    result_rows("n_obs", length(residuals(model)), "model"),
    result_rows("contrast_estimate", posthoc$estimate, treats),
    result_rows("contrast_se", posthoc$se, treats)
  )
  if (!is.null(posthoc$p_two_sided)) {
    rows <- c(rows, list(result_rows("contrast_p_two_sided", posthoc$p_two_sided, treats)))
  }
  write_result_table(rows, file, cfg)
}

#' Output path helpers
#' @param cfg Configuration list.
#' @param file File name.
#' @return Full path; the folder is created if needed.
figure_path <- function(cfg, file) {
  dir.create(file.path(cfg$output_dir, "figures"), showWarnings = FALSE, recursive = TRUE)
  file.path(cfg$output_dir, "figures", file)
}
text_path <- function(cfg, file) {
  dir.create(file.path(cfg$output_dir, "text"), showWarnings = FALSE, recursive = TRUE)
  file.path(cfg$output_dir, "text", file)
}
