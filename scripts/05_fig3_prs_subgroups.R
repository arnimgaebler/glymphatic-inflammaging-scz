# -----------------------------------------------------------------------------
# 05_fig3_prs_subgroups.R
# Purpose : Comparison of DTI-ALPS / composite CPV between controls and patients
#           with low vs. high pathway-specific polygenic risk (median split of
#           the PRS computed in prs/, Figure 3C-E).
#             DTI-ALPS: linear model, F test, one-sided Dunnett tests (lower ALPS)
#             CPV     : robust linear model, Wald-type F test, emmeans contrasts,
#                       one-sided (higher CPV), FDR
#           Covariates: age, eTIV, gender.
#           Groupings (immune: 3C, aging: 3D, reactive oxygen species: 3E) are
#           analysed for both DTI-ALPS and CPV.
# Input   : data/all_data_0524_rest_corrected.xlsx (PRS columns immune, aging, reactiveOxygen),
#           data/cpv_freesurfer.xlsx
# Output  : results/tables/fig3c_alps_prs_immune_groups.csv, fig3d_alps_prs_aging_groups.csv,
#           fig3e_alps_prs_ros_groups.csv,
#           fig3c_cpv_prs_immune_groups.csv, fig3d_cpv_prs_aging_groups.csv,
#           fig3e_cpv_prs_ros_groups.csv
#           results/figures/ the same six names with .png and .svg (violin plots)
# Requires: MASS, car, multcomp, emmeans, dplyr, ggplot2, ggpubr, scales, svglite
# -----------------------------------------------------------------------------

prepared <- prepare_in_vivo_data(cfg)
d <- prepared$data

prs_colors <- function(name) {
  setNames(c("lightgray", "#40E0D0", "#006400"),
           c("CTR", paste0("SCZ PRS\n", name, "-"), paste0("SCZ PRS\n", name, "+")))
}
prs_shapes <- function(name) {
  setNames(c(17, 15, 15), c("CTR", paste0("SCZ PRS\n", name, "-"), paste0("SCZ PRS\n", name, "+")))
}

#' Median-split groups of one pathway PRS
#' @param prs_column Column with the PRS (e.g. "immune").
#' @param raw_label Label used in the group coding (e.g. "immune", "ROS").
#' @param display_label Label shown in the figure (e.g. "Immune", "ROS").
make_prs_groups <- function(d, prs_column, raw_label, display_label) {
  low <- paste0("SCZ PRS ", raw_label, "-")
  high <- paste0("SCZ PRS ", raw_label, "+")
  median_split_groups(d$group, d[[prs_column]], low = low, high = high,
                      levels = c("CTR", low, high),
                      labels = c("CTR", paste0("SCZ PRS\n", display_label, "-"),
                                 paste0("SCZ PRS\n", display_label, "+")))
}

d$immune_groups2 <- make_prs_groups(d, "immune", "immune", "Immune")
d$reactiveOxygen_groups2 <- make_prs_groups(d, "reactiveOxygen", "ROS", "ROS")
d$aging_groups2 <- make_prs_groups(d, "aging", "aging", "Aging")

#' DTI-ALPS comparison for one PRS grouping (lm + one-sided Dunnett)
#' file_name: stem of the result table (.csv) and figure (.png, .svg)
run_alps_prs <- function(d, group_var, name, file_name) {
  d_plot <- drop_missing_group(d, group_var)
  lm_alps <- lm(as.formula(paste("alps ~", group_var, "+ age + eTIV + gender")), data = d)
  print(summary(lm_alps))
  p_group <- anova_group_p(lm_alps, group_var)
  posthoc <- dunnett_lm(lm_alps, group_var, alternative = "less")
  summ <- group_summary(d_plot, group_var, "alps")
  export_group_comparison(paste0(file_name, ".csv"), lm_alps, p_group, posthoc, summ, cfg)
  p <- plot_group_violin(d_plot, group_var, "alps", summ, posthoc$p_adjusted,
                         subtitle = test_subtitle(p_group, "f_group"),
                         colors = prs_colors(name), shapes = prs_shapes(name), y_label = "ALPS",
                         style = violin_style("subgroup", axis_text_x = 14), x_labels = figure_text,
                         seed = cfg$plot_jitter_seed)
  save_figure(p, cfg, file_name, png_size = c(11.0, 11.0))
}

#' Composite CPV comparison for one PRS grouping (rlm + emmeans, one-sided, FDR)
run_cpv_prs <- function(d, group_var, name, file_name) {
  d_plot <- drop_missing_group(d, group_var)
  rlm_cpv <- MASS::rlm(as.formula(paste("cpv_composite_scaled ~", group_var, "+ age + eTIV + gender")),
                       data = d)
  print(summary(rlm_cpv))
  p_group <- anova_group_p(rlm_cpv, group_var)
  posthoc <- emm_contrasts_vs_control(rlm_cpv, group_var, direction = "greater")
  summ <- group_summary(d_plot, group_var, "cpv_composite_scaled")
  export_group_comparison(paste0(file_name, ".csv"), rlm_cpv, p_group, posthoc, summ, cfg)
  p <- plot_group_violin(d_plot, group_var, "cpv_composite_scaled", summ, posthoc$p_adjusted,
                         subtitle = test_subtitle(p_group, "f_group"),
                         colors = prs_colors(name), shapes = prs_shapes(name),
                         y_label = "CPV [Z-Score]", style = violin_style("subgroup", axis_text_x = 14), x_labels = figure_text,
                         seed = cfg$plot_jitter_seed)
  save_figure(p, cfg, file_name, png_size = c(11.0, 11.0))
}

# ---- DTI-ALPS ---------------------------------------------------------------------
run_alps_prs(d, "immune_groups2", "Immune", "fig3c_alps_prs_immune_groups")
run_alps_prs(d, "aging_groups2", "Aging", "fig3d_alps_prs_aging_groups")
run_alps_prs(d, "reactiveOxygen_groups2", "ROS", "fig3e_alps_prs_ros_groups")

# ---- Composite CPV --------------------------------------------------------------------
run_cpv_prs(d, "immune_groups2", "Immune", "fig3c_cpv_prs_immune_groups")
run_cpv_prs(d, "aging_groups2", "Aging", "fig3d_cpv_prs_aging_groups")
run_cpv_prs(d, "reactiveOxygen_groups2", "ROS", "fig3e_cpv_prs_ros_groups")
