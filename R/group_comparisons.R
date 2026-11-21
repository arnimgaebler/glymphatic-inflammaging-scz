# -----------------------------------------------------------------------------
# R/group_comparisons.R
# Purpose : Post-hoc tests used for the three-group comparisons
#           (controls vs. two patient subgroups) of Figures 1-3 and 8:
#             - Dunnett tests for ordinary linear models (multcomp)
#             - estimated-marginal-means contrasts vs. controls with one-sided
#               p-values and FDR (Benjamini-Hochberg) correction (emmeans),
#               used for robust linear models and HC3 linear models
#             - Wald chi-square test of the group effect with HC3 standard errors
#             - descriptive group summaries (mean and 90% CI) for the figures
# Requires: car, multcomp, emmeans, sandwich, dplyr
# -----------------------------------------------------------------------------

#' Overall group effect from a type-II ANOVA table (car::Anova)
#'
#' F test for lm objects; Wald-type F test for MASS::rlm objects.
#' @param model Fitted lm or rlm model.
#' @param group_var Name of the group factor.
#' @return p-value of the group effect.
anova_group_p <- function(model, group_var) {
  anova_tab <- as.data.frame(car::Anova(model, type = 2))
  as.numeric(anova_tab[group_var, "Pr(>F)"])
}

#' One-sided Dunnett tests (each patient subgroup vs. controls) for an lm
#' @param model Fitted lm.
#' @param group_var Name of the group factor (first level = control group).
#' @param alternative "less" or "greater" (direction of the hypothesis).
#' @return list(p_adjusted = Dunnett-adjusted one-sided p-values,
#'   estimate, se, glht = summary.glht object).
dunnett_lm <- function(model, group_var, alternative) {
  linfct <- do.call(multcomp::mcp, setNames(list("Dunnett"), group_var))
  glht_fit <- multcomp::glht(model, linfct = linfct, alternative = alternative)
  glht_sum <- summary(glht_fit)
  list(p_adjusted = as.numeric(glht_sum$test$pvalues),
       estimate = glht_sum$test$coefficients,
       se = glht_sum$test$sigma,
       glht = glht_sum)
}

#' Convert two-sided p-values of t/z statistics into one-sided p-values
#' @param p_two_sided Two-sided p-values.
#' @param estimate Estimates (or test statistics) with the same sign.
#' @param direction "less" (H1: estimate < 0) or "greater" (H1: estimate > 0).
#' @param zero_supports_h1 If TRUE an estimate of exactly 0 is treated as
#'   pointing in the hypothesised direction (only matters for estimate == 0).
#' @return One-sided p-values.
one_sided_p <- function(p_two_sided, estimate, direction, zero_supports_h1 = FALSE) {
  in_direction <- if (direction == "less") {
    if (zero_supports_h1) estimate <= 0 else estimate < 0
  } else {
    if (zero_supports_h1) estimate >= 0 else estimate > 0
  }
  ifelse(in_direction, p_two_sided / 2, 1 - p_two_sided / 2)
}

#' Contrasts of each patient subgroup vs. controls based on estimated marginal means
#'
#' Unadjusted two-sided contrast p-values are converted to one-sided p-values
#' and then FDR-corrected (Benjamini-Hochberg) across the two contrasts.
#' @param model Fitted lm or rlm.
#' @param group_var Name of the group factor (first level = control group).
#' @param direction "less" or "greater".
#' @param vcov_matrix Optional covariance matrix (e.g. HC3) passed to emmeans.
#' @return list(p_adjusted, estimate, se, p_two_sided, contrasts = summary table).
emm_contrasts_vs_control <- function(model, group_var, direction, vcov_matrix = NULL) {
  emm <- if (is.null(vcov_matrix)) {
    emmeans::emmeans(model, specs = group_var)
  } else {
    emmeans::emmeans(model, specs = group_var, vcov. = vcov_matrix)
  }
  contr <- emmeans::contrast(emm, "trt.vs.ctrl", ref = 1, adjust = "none")
  s <- summary(contr)
  p_one <- one_sided_p(s$p.value, s$estimate, direction)
  list(p_adjusted = p.adjust(p_one, method = "BH"),
       estimate = s$estimate, se = s$SE, p_two_sided = s$p.value,
       contrasts = s)
}

#' Wald chi-square test of the group effect with a supplied covariance matrix
#'
#' Tests that both group coefficients are zero (car::linearHypothesis), used
#' with HC3 heteroscedasticity-consistent standard errors.
#' @param model Fitted lm.
#' @param group_var Name of the group factor.
#' @param vcov_matrix Covariance matrix (e.g. sandwich::vcovHC(model, type = "HC3")).
#' @return p-value.
wald_group_p <- function(model, group_var, vcov_matrix) {
  cn <- names(coef(model))
  idx <- which(startsWith(cn, group_var))
  L <- matrix(0, nrow = length(idx), ncol = length(cn), dimnames = list(cn[idx], cn))
  for (i in seq_along(idx)) L[i, idx[i]] <- 1
  wald <- car::linearHypothesis(model, hypothesis.matrix = L,
                                vcov. = vcov_matrix, test = "Chisq")
  wald$`Pr(>Chisq)`[2]
}

#' Group means with 90% confidence intervals (for the figures)
#'
#' n counts the rows of a group with a non-missing outcome (the original counted
#' all rows, which inflated n for the DNAm controls; CHANGES.md Nr. 8).
#' @param d data.frame without missing group.
#' @param group_var Group factor name.
#' @param outcome Outcome column name.
#' @return Tibble with group, n, mean, se, ci_low, ci_high.
group_summary <- function(d, group_var, outcome) {
  d %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::summarise(
      n = sum(!is.na(.data[[outcome]])),
      mean = mean(.data[[outcome]], na.rm = TRUE),
      se = sd(.data[[outcome]], na.rm = TRUE) / sqrt(n),
      ci_low = mean - qt(0.95, df = n - 1) * se,
      ci_high = mean + qt(0.95, df = n - 1) * se,
      .groups = "drop"
    )
}

#' Rows with a non-missing group (factor levels kept)
#' @param d data.frame.
#' @param group_var Group factor name.
#' @return Filtered data.frame.
drop_missing_group <- function(d, group_var) {
  d[!is.na(d[[group_var]]), , drop = FALSE]
}
