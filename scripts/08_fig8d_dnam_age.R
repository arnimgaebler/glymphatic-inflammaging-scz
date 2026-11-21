# -----------------------------------------------------------------------------
# 08_fig8d_dnam_age.R
# Purpose : DNA methylation (PCGrimAge) age in external reference controls and
#           patient subgroups defined by glymphatic markers (Figure 8D,
#           Section 4.10). The age gaps (AgeGap_PCGrimAge) are computed in dnam/.
#           Part A - DNAm age gap ~ group + age + gender, linear model with HC3
#             standard errors (unequal variances; Levene test printed), Wald
#             chi-square test of the group effect, emmeans contrasts vs.
#             controls, one-sided (greater), FDR.
#             Groups: median split of DTI-ALPS or of the composite CPV (patients).
#           Part B - age regression: predicted DNAm age (age at blood sampling +
#             age gap) ~ age at blood sampling x group + gender; full vs.
#             reduced model F test; intercept (at the reference age) and slope
#             contrasts vs. controls (emmeans, Dunnett, two-sided).
#             Groups: median split of DTI-ALPS or of the composite CPV (patients).
# Input   : data/alldata_newDNAm.csv, data/controls_DNAm.csv
# Output  : results/tables/fig8d_dnam_age_gap_alps_groups.csv, fig8d_dnam_age_gap_cpv_groups.csv,
#           fig8d_dnam_age_alps_regression.csv, fig8d_dnam_age_cpv_regression.csv
#           results/text/DNAm_age_alps_groups_intercept26_slope_210726.txt,
#           DNAm_age_cpv_groups_intercept26_slope_210726.txt
#           results/figures/ the same four names with .png and .svg (scatter plots:
#           *_regression; violin plots: *_groups)
# Requires: readr, car, sandwich, emmeans, dplyr, ggplot2, ggpubr, svglite
# -----------------------------------------------------------------------------

#' DNAm age gap comparison with HC3 standard errors (Part A)
#' file_name: stem of the result table (.csv) and figure (.png, .svg)
dnam_gap_comparison <- function(d, group_var, colors, x_labels, file_name) {
  print(car::leveneTest(as.formula(paste("AgeGap_PCGrimAge ~", group_var)), data = d))
  lm_dnam <- lm(as.formula(paste("AgeGap_PCGrimAge ~", group_var, "+ age + gender")), data = d)
  V_HC3 <- sandwich::vcovHC(lm_dnam, type = "HC3")
  posthoc <- emm_contrasts_vs_control(lm_dnam, group_var, direction = "greater", vcov_matrix = V_HC3)
  p_group <- wald_group_p(lm_dnam, group_var, V_HC3)
  d_plot <- drop_missing_group(d, group_var)
  summ <- group_summary(d_plot, group_var, "AgeGap_PCGrimAge")
  export_group_comparison(paste0(file_name, ".csv"), lm_dnam, p_group, posthoc, summ, cfg)
  shapes <- setNames(c(17, 15, 15), names(colors))
  p <- plot_group_violin(d_plot, group_var, "AgeGap_PCGrimAge", summ, posthoc$p_adjusted,
                         subtitle = test_subtitle(p_group, "chisq_group"),
                         colors = colors, shapes = shapes, y_label = "DNAm Age Gap",
                         style = violin_style("aging"), x_labels = x_labels,
                         seed = cfg$plot_jitter_seed)
  save_figure(p, cfg, file_name, png_size = c(20.8, 24.1), svg_size = c(8.2, 9.5))
}

# ---- Part A: DNAm age gap, ALPS-based groups ---------------------------------------
d <- read_dnam_table(cfg)
d$alps <- d$alps_mean
d$alps_groups_median <- median_split_groups(
  d$group, patients_only(d$alps, d$group), low = "SCZ low alps", high = "SCZ high alps",
  levels = c("CTR", "SCZ high alps", "SCZ low alps"), labels = c("CTR", "SCZ ALPS+", "SCZ ALPS-"))
d <- drop_duplicated_columns(d)
dnam_gap_comparison(d, "alps_groups_median",
                    colors = c("CTR" = "lightgray", "SCZ ALPS+" = "mediumorchid2", "SCZ ALPS-" = "purple3"),
                    x_labels = c("CTR" = "CTR", "SCZ ALPS+" = "SCZ \nALPS+", "SCZ ALPS-" = "SCZ \nALPS-"),
                    file_name = "fig8d_dnam_age_gap_alps_groups")

# ---- Part A: DNAm age gap, CPV-based groups (composite CPV) ---------------------------
d <- read_dnam_table(cfg)
d <- add_cpv_composite(d)
d$cpv_groups_median <- median_split_groups(
  d$group, patients_only(d$cpv_composite_scaled, d$group), low = "SCZ low cpv", high = "SCZ high cpv",
  levels = c("CTR", "SCZ low cpv", "SCZ high cpv"), labels = c("CTR", "SCZ cpv-", "SCZ cpv+"))
d <- drop_duplicated_columns(d)
dnam_gap_comparison(d, "cpv_groups_median",
                    colors = c("CTR" = "lightgray", "SCZ cpv-" = "mediumorchid2", "SCZ cpv+" = "purple3"),
                    x_labels = c("CTR" = "CTR", "SCZ cpv+" = "SCZ \nCPV+", "SCZ cpv-" = "SCZ \nCPV-"),
                    file_name = "fig8d_dnam_age_gap_cpv_groups")

# ---- Part B: predicted DNAm age vs. age at blood sampling -----------------------------
d <- read_dnam_table(cfg)
d <- add_cpv_composite(d)
d$alps <- d$alps_mean
d$alps_groups_median <- median_split_groups(
  d$group, patients_only(d$alps, d$group), low = "SCZ low alps", high = "SCZ high alps",
  levels = c("CTR", "SCZ low alps", "SCZ high alps"), labels = c("CTR", "SCZ ALPS-", "SCZ ALPS+"))
d <- drop_duplicated_columns(d)
# External reference controls (appended rows) have no separate blood-sampling age
ext_rows <- cfg$first_external_control_row:nrow(d)
d$age_bloodsampling[ext_rows] <- d$age[ext_rows]
d$predicted_PCGrimAge_biasmodel <- d$age_bloodsampling + d$AgeGap_PCGrimAge

label <- age_regression(d, "predicted_PCGrimAge_biasmodel", "age_bloodsampling", "alps_groups_median",
                        "gender", cfg$reference_age_dnam_age,
                        "DNAm_age_alps_groups_intercept26_slope_210726.txt",
                        "fig8d_dnam_age_alps_regression.csv", cfg = cfg, print_intercept_twice = TRUE)
p <- plot_age_regression(d[d$alps_groups_median %in% c("CTR", "SCZ ALPS-", "SCZ ALPS+"), ],
                         "age_bloodsampling", "predicted_PCGrimAge_biasmodel", "alps_groups_median",
                         groups = c("CTR", "SCZ ALPS+", "SCZ ALPS-"),
                         colors = c("CTR" = "lightgray", "SCZ ALPS+" = "mediumorchid2", "SCZ ALPS-" = "purple3"),
                         legend_breaks = c("CTR", "SCZ ALPS+", "SCZ ALPS-"), subtitle = label,
                         y_label = "Predicted DNAm Age [y]", reference_age = cfg$reference_age_dnam_age,
                         band_alpha = 0.40)
save_figure(p, cfg, "fig8d_dnam_age_alps_regression", png_size = c(20.8, 24.1), svg_size = c(8.2, 9.5))

d$cpv_groups_median <- median_split_groups(
  d$group, patients_only(d$cpv_composite_scaled, d$group), low = "SCZ low cpv", high = "SCZ high cpv",
  levels = c("CTR", "SCZ low cpv", "SCZ high cpv"), labels = c("CTR", "SCZ CPV-", "SCZ CPV+"))
d <- drop_duplicated_columns(d)

label <- age_regression(d, "predicted_PCGrimAge_biasmodel", "age_bloodsampling", "cpv_groups_median",
                        "gender", cfg$reference_age_dnam_age,
                        "DNAm_age_cpv_groups_intercept26_slope_210726.txt",
                        "fig8d_dnam_age_cpv_regression.csv", cfg = cfg)
p <- plot_age_regression(d[d$cpv_groups_median %in% c("CTR", "SCZ CPV-", "SCZ CPV+"), ],
                         "age_bloodsampling", "predicted_PCGrimAge_biasmodel", "cpv_groups_median",
                         groups = c("CTR", "SCZ CPV-", "SCZ CPV+"),
                         colors = c("CTR" = "lightgray", "SCZ CPV-" = "mediumorchid2", "SCZ CPV+" = "purple3"),
                         legend_breaks = c("CTR", "SCZ CPV-", "SCZ CPV+"), subtitle = label,
                         y_label = "Predicted DNAm Age [y]", reference_age = cfg$reference_age_dnam_age)
save_figure(p, cfg, "fig8d_dnam_age_cpv_regression", png_size = c(20.8, 24.1), svg_size = c(8.2, 9.5))
