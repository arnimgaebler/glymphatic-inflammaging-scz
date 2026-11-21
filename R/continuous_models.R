# -----------------------------------------------------------------------------
# R/continuous_models.R
# Purpose : Continuous association models of the glymphatic markers with
#           inflammation principal components and pathway PRS in patients
#           (Figures 2C and 3B):
#             DTI-ALPS: ordinary linear model (lm)
#             CPV     : robust linear model (MASS::rlm)
#           One-sided p-values in the hypothesised direction, Benjamini-Hochberg
#           FDR correction within each glymphatic marker.
# Requires: MASS
# -----------------------------------------------------------------------------

#' Fit one model per (glymphatic marker, predictor) pair
#'
#' Hypotheses (one-sided): a higher predictor value (more inflammation, higher
#' genetic risk) goes with LOWER DTI-ALPS (H1: beta < 0) and HIGHER CPV
#' (H1: beta > 0). Predictors listed in `expected_positive_with_alps` have the
#' reversed hypothesis (e.g. lymphocyte counts, where lower values indicate more
#' inflammation): H1 beta > 0 for ALPS and beta < 0 for CPV.
#'
#' For rlm the residual degrees of freedom are n - number of coefficients, with
#' n = rows with a non-missing predictor (rows with missing covariates would
#' still be counted; there are none in the study data).
#' @param d Patient data.frame.
#' @param outcomes Glymphatic marker columns; supported: "ALPS" (lm), "CPV" (rlm).
#' @param predictors Predictor columns.
#' @param covariates Covariate string appended to the formula, e.g. " + age + eTIV".
#' @param expected_positive_with_alps Predictors with reversed hypothesis.
#' @return data.frame with brain_index, blood_index, method, df, beta, t_value,
#'   p_value (one-sided), p_raw (two-sided), p_fdr, star; rows ordered by
#'   glymphatic marker (alphabetically), then predictor.
fit_continuous_marker_models <- function(d, outcomes, predictors, covariates,
                                         expected_positive_with_alps = character(0)) {
  res <- data.frame()
  for (outcome in outcomes) {
    for (predictor in predictors) {
      d_model <- d[!is.na(d[[predictor]]), , drop = FALSE]
      f <- as.formula(paste(outcome, "~", predictor, covariates))
      if (outcome == "ALPS") {
        method <- "lm"
        s <- summary(lm(f, data = d_model))
        beta <- s$coefficients[predictor, "Estimate"]
        t_value <- s$coefficients[predictor, "t value"]
        df_value <- s$df[2]
        p_raw <- s$coefficients[predictor, "Pr(>|t|)"]
      } else if (outcome == "CPV") {
        method <- "rlm"
        m <- MASS::rlm(f, data = d_model)
        s <- summary(m)
        beta <- s$coefficients[predictor, "Value"]
        t_value <- s$coefficients[predictor, "t value"]
        df_value <- nrow(d_model) - length(coef(m))
        p_raw <- 2 * pt(abs(t_value), df = df_value, lower.tail = FALSE)
      } else {
        stop("Outcome must be 'ALPS' or 'CPV'.")
      }
      # H1 direction: beta > 0 ("positive") or beta < 0
      expected_positive <- predictor %in% expected_positive_with_alps
      if (outcome == "CPV") expected_positive <- !expected_positive
      p_value <- pt(t_value, df = df_value, lower.tail = !expected_positive)

      res <- rbind(res, data.frame(brain_index = outcome, blood_index = predictor,
                                   method = method, df = df_value, beta = beta,
                                   t_value = t_value, p_value = p_value, p_raw = p_raw))
    }
  }
  # FDR within each glymphatic marker
  by_outcome <- split(res, res$brain_index)
  for (i in seq_along(by_outcome)) {
    by_outcome[[i]]$p_fdr <- p.adjust(by_outcome[[i]]$p_value, method = "BH")
  }
  res <- do.call(rbind, by_outcome)
  rownames(res) <- NULL
  res$star <- significance_stars(res$p_fdr, res$p_value)
  res
}

#' Significance labels of the heatmaps
#'
#' "**" / "*": FDR-corrected p < 0.01 / < 0.05; "(**)" / "(*)": only the
#' uncorrected one-sided p < 0.01 / < 0.05.
#' @param p_fdr,p_value Numeric vectors.
#' @return Character vector.
significance_stars <- function(p_fdr, p_value) {
  ifelse(p_fdr < 0.01, "**",
         ifelse(p_fdr < 0.05, "*",
                ifelse(p_value < 0.01, "(**)",
                       ifelse(p_value < 0.05, "(*)", ""))))
}
