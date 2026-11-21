# -----------------------------------------------------------------------------
# 06_fig4_structural_equation_models.R
# Purpose : Structural equation models linking peripheral inflammation,
#           DTI-ALPS, composite CPV and cognition (BACS total score)
#           (Figure 4, Supplementary Figure 1, Section 4.7).
#             Inflammation = z-scored mean of z(-PC1) and z(PC3).
#             Model 1 (primary): inflammation -> ALPS -> CPV -> BACS, plus inflammation -> CPV
#             Model 2: as model 1 without inflammation -> CPV
#             Model 3: inflammation -> CPV -> ALPS -> BACS, plus inflammation -> ALPS
#             Model 4: as model 3 without inflammation -> ALPS
#           Nested models compared with likelihood-ratio (chi-square difference) tests.
#           These four models are the ones shown in the preprint (Figure 4: model 1;
#           Supplementary Figure 1: all four).
#           lavaan default estimation (ML, listwise deletion): only patients
#           with complete data enter the models (controls have no blood/BACS data).
#           p-values printed by lavaan are two-sided. The regression paths are
#           tested one-sided in the hypothesised direction (p/2 if the estimate
#           points in that direction, 1 - p/2 otherwise; directions in
#           `path_hypotheses` below); the one-sided p-values are appended to the
#           text reports and written to fig4_sem_one_sided_p.csv.
#           Data: the in vivo table as for Figure 2 (no DNA methylation or brain age
#           data; the original script read the DNAm tables, whose external controls
#           have no values in the SEM variables).
# Input   : data/all_data_0524_rest_corrected.xlsx, data/cpv_freesurfer.xlsx
# Output  : results/text/mySEM1_SEM2_140726.txt, mySEM3_SEM4_140726.txt
#           results/tables/fig4_sem_models.csv (lavaan estimates, two-sided p, fit)
#           results/tables/fig4_sem_one_sided_p.csv (one-sided p of the paths)
# Requires: readxl, psych, lavaan
# -----------------------------------------------------------------------------

prepared <- prepare_in_vivo_data(cfg)
d <- prepared$data
print(summary(prepared$pca))

d$PC1_PC3_mean_scaled <- scale((scale(d$PC1_inv) + scale(d$PC3)) / 2)
d$bacs_total_scaled <- scale(d$bacs_total)
d$alps_scaled <- scale(d$alps_mean)

sem_models <- list(
  fit = '
    bacs_total_scaled ~ cpv_composite_scaled
    cpv_composite_scaled ~ alps_scaled + PC1_PC3_mean_scaled
    alps_scaled ~ PC1_PC3_mean_scaled
  ',
  fit2 = '
    bacs_total_scaled ~ cpv_composite_scaled
    cpv_composite_scaled ~ alps_scaled
    alps_scaled ~ PC1_PC3_mean_scaled
  ',
  fit3 = '
    bacs_total_scaled ~ alps_scaled
    alps_scaled ~ cpv_composite_scaled + PC1_PC3_mean_scaled
    cpv_composite_scaled ~ PC1_PC3_mean_scaled
  ',
  fit4 = '
    bacs_total_scaled ~ alps_scaled
    alps_scaled ~ cpv_composite_scaled
    cpv_composite_scaled ~ PC1_PC3_mean_scaled
  ')
fits <- lapply(sem_models, function(m) lavaan::sem(m, data = d))

# Hypothesised direction of every regression path ("outcome ~ predictor"):
# more inflammation -> lower ALPS and higher CPV; lower ALPS <-> higher CPV;
# higher CPV / lower ALPS -> lower BACS
path_hypotheses <- c(
  "alps_scaled ~ PC1_PC3_mean_scaled"          = "less",
  "cpv_composite_scaled ~ PC1_PC3_mean_scaled" = "greater",
  "cpv_composite_scaled ~ alps_scaled"         = "less",
  "alps_scaled ~ cpv_composite_scaled"         = "less",
  "bacs_total_scaled ~ cpv_composite_scaled"   = "less",
  "bacs_total_scaled ~ alps_scaled"            = "greater")

#' One-sided p-values of the regression paths of a fitted model
#' @param fit lavaan fit.
#' @return data.frame(path, h1, est, std_all, p_two_sided, p_one_sided).
one_sided_paths <- function(fit) {
  pe <- lavaan::parameterEstimates(fit, standardized = TRUE)
  pe <- pe[pe$op == "~", ]
  path <- paste(pe$lhs, "~", pe$rhs)
  stopifnot(all(path %in% names(path_hypotheses)))
  direction <- unname(path_hypotheses[path])
  data.frame(path = path, h1 = ifelse(direction == "less", "beta < 0", "beta > 0"),
             est = pe$est, std_all = pe$std.all, p_two_sided = pe$pvalue,
             p_one_sided = mapply(one_sided_p, pe$pvalue, pe$est, direction),
             stringsAsFactors = FALSE)
}
paths <- lapply(fits, one_sided_paths)

# Text reports (same content and order as the reports behind the preprint,
# followed by the one-sided p-values of the paths)
write_sem_report <- function(file, a, b) {
  sink(text_path(cfg, file))
  on.exit(sink())
  print(summary(fits[[a]], standardized = TRUE))
  print(lavaan::fitMeasures(fits[[a]]))
  print(summary(fits[[b]], standardized = TRUE))
  print(lavaan::fitMeasures(fits[[b]]))
  # likelihood-ratio test of the nested models (called with the model names so
  # that the printed table is labelled "fit", "fit2", ...)
  print(eval(call("anova", as.name(a), as.name(b)), envir = list2env(fits)))
  for (m in c(a, b)) {
    cat("\nOne-sided p-values of the regression paths (hypothesised direction), model", m, "\n")
    print(paths[[m]], row.names = FALSE, digits = 4)
  }
}
write_sem_report("mySEM1_SEM2_140726.txt", "fit", "fit2")
write_sem_report("mySEM3_SEM4_140726.txt", "fit3", "fit4")

rows <- list()
for (fit_name in names(fits)) {
  pe <- lavaan::parameterEstimates(fits[[fit_name]], standardized = TRUE)
  lab <- paste(fit_name, pe$lhs, pe$op, pe$rhs)
  fm <- lavaan::fitMeasures(fits[[fit_name]], c("npar", "chisq", "df", "pvalue", "cfi", "tli",
                                                "rmsea", "srmr", "aic", "bic", "ntotal"))
  rows <- c(rows, list(result_rows("est", pe$est, lab), result_rows("se", pe$se, lab),
                       result_rows("pvalue", pe$pvalue, lab),
                       result_rows("std_all", pe$std.all, lab),
                       result_rows("fit_measure", fm, paste(fit_name, names(fm)))))
}
write_result_table(rows, "fig4_sem_models.csv", cfg)

rows <- list()
for (fit_name in names(paths)) {
  lab <- paste(fit_name, paths[[fit_name]]$path)
  rows <- c(rows, list(result_rows("p_one_sided", paths[[fit_name]]$p_one_sided, lab),
                       result_rows("p_two_sided", paths[[fit_name]]$p_two_sided, lab),
                       result_rows("est", paths[[fit_name]]$est, lab)))
}
write_result_table(rows, "fig4_sem_one_sided_p.csv", cfg)
