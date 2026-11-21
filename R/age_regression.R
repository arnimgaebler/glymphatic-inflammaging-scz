# -----------------------------------------------------------------------------
# R/age_regression.R
# Purpose : Predicted (brain or DNAm) age regressed on chronological age with
#           group-specific intercepts and slopes (Figure 8C/D, scatter panels).
# Requires: emmeans
# -----------------------------------------------------------------------------

#' Age regression with group-specific intercepts and slopes
#'
#' Fits  y ~ x + gender  (reduced) and  y ~ x * group + gender  (full) and
#' compares them with an F test (stats::anova; labelled "LRT" in the figures).
#' Group differences in the intercept (evaluated at `reference_age`) and in the
#' slope are tested against controls with emmeans/emtrends contrasts
#' (Dunnett adjustment, two-sided). Writes the contrasts to a text report and
#' the model coefficients to a table.
#' @param d Data.
#' @param y Outcome column (predicted age).
#' @param x Chronological age column.
#' @param group_var Group factor (reference level "CTR").
#' @param gender_var Gender column used as covariate.
#' @param reference_age Age at which group intercepts are compared.
#' @param text_file,table_file Output file names.
#' @param cfg Configuration list.
#' @param print_intercept_twice Reproduces a report in which the intercept
#'   contrasts were printed twice (DNAm age, ALPS groups).
#' @return Subtitle label for the figure ("LRT (null vs full): p = ...").
age_regression <- function(d, y, x, group_var, gender_var, reference_age, text_file, table_file,
                           cfg, print_intercept_twice = FALSE) {
  m_reduced <- lm(as.formula(paste(y, "~", x, "+", gender_var)), data = d)
  m_full <- lm(as.formula(paste(y, "~", x, "*", group_var, "+", gender_var)), data = d)
  print(summary(m_reduced))
  print(summary(m_full))
  lrt_res <- anova(m_reduced, m_full)
  print(lrt_res)
  p_val <- lrt_res$`Pr(>F)`[2]

  sink(text_path(cfg, text_file))
  on.exit(sink(), add = TRUE)
  emm_at_ref <- emmeans::emmeans(m_full, specs = group_var, at = setNames(list(reference_age), x))
  contr <- emmeans::contrast(emm_at_ref, method = "trt.vs.ctrl", ref = "CTR", adjust = "dunnett")
  print(summary(contr))
  if (print_intercept_twice) print(summary(contr))
  s <- as.data.frame(summary(contr))
  print(data.frame(contrast = s$contrast, p_value_print = format_p(s$p.value)))
  slopes <- emmeans::emtrends(m_full, specs = group_var, var = x)
  contr_slope <- emmeans::contrast(slopes, method = "trt.vs.ctrl", ref = "CTR", adjust = "dunnett")
  print(summary(contr_slope))
  s <- as.data.frame(summary(contr_slope))
  print(data.frame(contrast = s$contrast, p_value_print = format_p(s$p.value)))

  write_result_table(list(
    result_rows("coef_full", coef(m_full)),
    result_rows("coef_reduced", coef(m_reduced)),
    result_rows("n_obs_full", length(residuals(m_full)), "model"),
    result_rows("p_full_vs_reduced", p_val, "F test")), table_file, cfg)
  test_subtitle(p_val, "full_vs_red")   # "LRT (null vs full): p = ..." (preprint style)
}
