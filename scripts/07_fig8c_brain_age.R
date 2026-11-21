# -----------------------------------------------------------------------------
# 07_fig8c_brain_age.R
# Purpose : MRI brain age in controls and patient subgroups defined by
#           glymphatic markers (Figure 8C, Section 4.9).
#           Part A - age regression: bias-corrected predicted brain age ~
#             age x group + gender; groups = median split of DTI-ALPS or of the
#             composite CPV within patients. Full vs. reduced (age + gender)
#             model compared with an F test (anova); group intercepts (at the
#             reference age) and slopes compared with controls (emmeans,
#             Dunnett adjustment, two-sided).
#           Part B - brain age gap ~ group + age + gender with groups from a
#             median split of DTI-ALPS or of the composite CPV within patients;
#             F test and one-sided (greater) Dunnett tests vs. controls.
# Input   : data/all_data_0524_rest_corrected.xlsx, data/cpv_freesurfer.xlsx, data/bag_all_20260713.xlsx
# Output  : results/text/brain_age_alps_groups_intercept_slope_210726.txt,
#           brain_age_cpv_groups_intercept_slope_210726.txt
#           results/tables/fig8c_brain_age_alps_regression.csv, fig8c_brain_age_cpv_regression.csv,
#           fig8c_brain_age_gap_alps_groups.csv, fig8c_brain_age_gap_cpv_groups.csv
#           results/figures/ the same four names with .png and .svg (scatter plots:
#           *_regression; violin plots: *_groups)
# Requires: readxl, emmeans, car, multcomp, dplyr, ggplot2, ggpubr, svglite
#           (age_regression() is defined in R/age_regression.R)
# -----------------------------------------------------------------------------

#' Read imaging + FreeSurfer tables, add composite CPV and brain age columns
load_brain_age_data <- function(cfg) {
  df <- read_imaging_table(cfg)
  df_fs <- read_freesurfer_cpv(cfg)
  d <- combine_by_row_position(df, df_fs)
  d <- add_tiv_normalised_freesurfer_cpv(d)
  d$gender_factor <- factor(d$gender_factor, levels = c("male", "female"))
  d <- add_cpv_composite(d)
  bag <- read_brain_age_matched(d, cfg)
  d$bag_corrected <- bag$brain_age_gap_residual
  d$brainAge_svr <- bag$pred_age_raw
  d$brainAge_predicted <- bag$pred_age_from_linear_bias_model
  d$pred_age_bias_corrected <- bag$pred_age_bias_corrected
  d$alps <- d$alps_mean
  d
}

# ---- Part A: brain age vs. age, ALPS-based groups ------------------------------------
d <- load_brain_age_data(cfg)
d$alps_groups_median <- median_split_groups(
  d$group, patients_only(d$alps, d$group), low = "SCZ low alps", high = "SCZ high alps",
  levels = c("CTR", "SCZ low alps", "SCZ high alps"), labels = c("CTR", "SCZ ALPS-", "SCZ ALPS+"))
d <- drop_duplicated_columns(d)

label <- age_regression(d, "pred_age_bias_corrected", "age", "alps_groups_median", "gender_factor",
                        cfg$reference_age_brain_age,
                        "brain_age_alps_groups_intercept_slope_210726.txt",
                        "fig8c_brain_age_alps_regression.csv", cfg = cfg)
p <- plot_age_regression(d[d$alps_groups_median %in% c("CTR", "SCZ ALPS-", "SCZ ALPS+"), ],
                         "age", "pred_age_bias_corrected", "alps_groups_median",
                         groups = c("CTR", "SCZ ALPS+", "SCZ ALPS-"),
                         colors = c("CTR" = "lightgray", "SCZ ALPS+" = "mediumorchid2", "SCZ ALPS-" = "purple3"),
                         legend_breaks = c("CTR", "SCZ ALPS+", "SCZ ALPS-"), subtitle = label,
                         y_label = "Predicted Brain Age [y]", reference_age = cfg$reference_age_brain_age,
                         band_alpha = 0.40)
save_figure(p, cfg, "fig8c_brain_age_alps_regression", png_size = c(20.8, 24.1), svg_size = c(8.2, 9.5))

# ---- Part A: brain age vs. age, CPV-based groups -------------------------------------
d$cpv_groups_median <- median_split_groups(
  d$group, patients_only(d$cpv_composite_scaled, d$group), low = "SCZ low cpv", high = "SCZ high cpv",
  levels = c("CTR", "SCZ low cpv", "SCZ high cpv"), labels = c("CTR", "SCZ CPV-", "SCZ CPV+"))
d <- drop_duplicated_columns(d)

label <- age_regression(d, "pred_age_bias_corrected", "age", "cpv_groups_median", "gender_factor",
                        cfg$reference_age_brain_age,
                        "brain_age_cpv_groups_intercept_slope_210726.txt",
                        "fig8c_brain_age_cpv_regression.csv", cfg = cfg)
p <- plot_age_regression(d[d$cpv_groups_median %in% c("CTR", "SCZ CPV-", "SCZ CPV+"), ],
                         "age", "pred_age_bias_corrected", "cpv_groups_median",
                         groups = c("CTR", "SCZ CPV-", "SCZ CPV+"),
                         colors = c("CTR" = "lightgray", "SCZ CPV-" = "mediumorchid2", "SCZ CPV+" = "purple3"),
                         legend_breaks = c("CTR", "SCZ CPV-", "SCZ CPV+"), subtitle = label,
                         y_label = "Predicted Brain Age [y]", reference_age = cfg$reference_age_brain_age)
save_figure(p, cfg, "fig8c_brain_age_cpv_regression", png_size = c(20.8, 24.1), svg_size = c(8.2, 9.5))

# ---- Part B: brain age gap in ALPS- and CPV-based groups (Figure 8C) ------------------

#' Brain age gap ~ group + age + gender; F test and one-sided (greater) Dunnett tests
#' file_name: stem of the result table (.csv) and figure (.png, .svg)
bag_group_comparison <- function(d, group_var, colors, x_labels, file_name) {
  lm_bag_corrected <- lm(as.formula(paste("bag_corrected ~", group_var, "+ age + gender")), data = d)
  print(summary(lm_bag_corrected))
  print(summary(lm(as.formula(paste("bag_corrected ~", group_var, "* age + gender")), data = d)))
  p_group <- anova_group_p(lm_bag_corrected, group_var)
  posthoc <- dunnett_lm(lm_bag_corrected, group_var, alternative = "greater")
  d_plot <- drop_missing_group(d, group_var)
  summ <- group_summary(d_plot, group_var, "bag_corrected")
  export_group_comparison(paste0(file_name, ".csv"), lm_bag_corrected, p_group, posthoc, summ, cfg)
  p <- plot_group_violin(d_plot, group_var, "bag_corrected", summ, posthoc$p_adjusted,
                         subtitle = test_subtitle(p_group, "f_group2"),
                         colors = colors, shapes = setNames(c(17, 15, 15), names(colors)),
                         y_label = "Brain Age Gap", style = violin_style("aging"),
                         x_labels = x_labels, seed = cfg$plot_jitter_seed)
  save_figure(p, cfg, file_name, png_size = c(20.8, 24.1), svg_size = c(8.2, 9.5))
}

d <- load_brain_age_data(cfg)
d$alps_groups_median <- median_split_groups(
  d$group, patients_only(d$alps, d$group), low = "SCZ low alps", high = "SCZ high alps",
  levels = c("CTR", "SCZ high alps", "SCZ low alps"), labels = c("CTR", "SCZ ALPS+", "SCZ ALPS-"))
d$cpv_groups_median <- median_split_groups(
  d$group, patients_only(d$cpv_composite_scaled, d$group), low = "SCZ low cpv", high = "SCZ high cpv",
  levels = c("CTR", "SCZ low cpv", "SCZ high cpv"), labels = c("CTR", "SCZ CPV-", "SCZ CPV+"))
d <- drop_duplicated_columns(d)

bag_group_comparison(d, "alps_groups_median",
                     colors = c("CTR" = "lightgray", "SCZ ALPS+" = "mediumorchid2", "SCZ ALPS-" = "purple3"),
                     x_labels = c("CTR" = "CTR", "SCZ ALPS+" = "SCZ \nALPS+", "SCZ ALPS-" = "SCZ \nALPS-"),
                     file_name = "fig8c_brain_age_gap_alps_groups")
bag_group_comparison(d, "cpv_groups_median",
                     colors = c("CTR" = "lightgray", "SCZ CPV-" = "mediumorchid2", "SCZ CPV+" = "purple3"),
                     x_labels = c("CTR" = "CTR", "SCZ CPV+" = "SCZ \nCPV+", "SCZ CPV-" = "SCZ \nCPV-"),
                     file_name = "fig8c_brain_age_gap_cpv_groups")
