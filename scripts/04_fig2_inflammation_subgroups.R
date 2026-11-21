# -----------------------------------------------------------------------------
# 04_fig2_inflammation_subgroups.R
# Purpose : Principal component analysis of the peripheral inflammatory markers
#           (Figure 2B) and comparison of DTI-ALPS / composite CPV between
#           controls and patients with low vs. high inflammation, defined by a
#           median split of PC1 (sign-inverted; Figure 2D) or PC3 (Figure 2E).
#             DTI-ALPS: linear model, F test, one-sided Dunnett tests (lower ALPS)
#             CPV     : robust linear model, Wald-type F test, emmeans contrasts,
#                       one-sided (higher CPV), FDR
#           Covariates: age, eTIV, gender.
# Input   : data/all_data_0524_rest_corrected.xlsx, data/cpv_freesurfer.xlsx
# Output  : results/tables/fig2_pca_inflammation.csv, fig2_pca_variance_explained.csv,
#           fig2d_alps_pc1_groups.csv, fig2e_alps_pc3_groups.csv,
#           fig2d_cpv_pc1_groups.csv, fig2e_cpv_pc3_groups.csv
#           results/figures/fig2d_{alps,cpv}_pc1_groups.{png,svg}, fig2e_{alps,cpv}_pc3_groups.{png,svg}
# Requires: psych, MASS, car, multcomp, emmeans, dplyr, ggplot2, ggpubr, scales, svglite
# -----------------------------------------------------------------------------

prepared <- prepare_in_vivo_data(cfg)
d <- prepared$data
pca <- prepared$pca

# ---- Figure 2B: PCA ---------------------------------------------------------------
print(psych::KMO(prepared$pca_input))                    # sampling adequacy
print(psych::cortest.bartlett(prepared$pca_input))       # sphericity
var_explained <- pca$sdev^2 / sum(pca$sdev^2)
write_result_table(list(
  result_rows("variance_explained", var_explained, colnames(pca$rotation)),
  result_rows("cumulative_variance", cumsum(var_explained), colnames(pca$rotation))),
  "fig2_pca_variance_explained.csv", cfg)
write_result_table(list(
  result_rows("sdev", pca$sdev, colnames(pca$rotation)),
  result_rows("loading", as.vector(pca$rotation),
              as.vector(outer(rownames(pca$rotation), colnames(pca$rotation), paste, sep = ":"))),
  result_rows("score_PC1", d$PC1, d$id),
  result_rows("score_PC3", d$PC3, d$id)),
  "fig2_pca_inflammation.csv", cfg)

# ---- Subgroups: median split of the (scaled) component scores -----------------------
inflammation_labels <- c("CTR", "SCZ\nInf-", "SCZ\nInf+")
d$PC1_inv_scaled_groups_median <- median_split_groups(
  d$group, d$PC1_inv_scaled, low = "SCZ infl-", high = "SCZ infl+",
  levels = c("CTR", "SCZ infl-", "SCZ infl+"), labels = inflammation_labels)
d$PC3_scaled_groups_median <- median_split_groups(
  d$group, d$PC3_scaled, low = "SCZ infl-", high = "SCZ infl+",
  levels = c("CTR", "SCZ infl-", "SCZ infl+"), labels = inflammation_labels)

inflammation_colors <- c("CTR" = "lightgray", "SCZ\nInf-" = "#E6AB02", "SCZ\nInf+" = "#E7298A")
inflammation_shapes <- c("CTR" = 17, "SCZ\nInf-" = 15, "SCZ\nInf+" = 15)

#' ALPS (lm + Dunnett) and CPV (rlm + emmeans) comparison for one grouping
#' alps_name, cpv_name: file name stem of the result table (.csv) and figure (.png, .svg)
run_inflammation_grouping <- function(d, group_var, alps_name, cpv_name) {
  d_plot <- drop_missing_group(d, group_var)

  f_alps <- as.formula(paste("alps ~", group_var, "+ age + eTIV + gender"))
  lm_alps <- lm(f_alps, data = d)
  print(summary(lm_alps))
  p_group <- anova_group_p(lm_alps, group_var)
  posthoc <- dunnett_lm(lm_alps, group_var, alternative = "less")
  summ <- group_summary(d_plot, group_var, "alps")
  export_group_comparison(paste0(alps_name, ".csv"), lm_alps, p_group, posthoc, summ, cfg)
  p <- plot_group_violin(d_plot, group_var, "alps", summ, posthoc$p_adjusted,
                         subtitle = test_subtitle(p_group, "f_group"),
                         colors = inflammation_colors, shapes = inflammation_shapes,
                         y_label = "ALPS", style = violin_style("subgroup"),
                         seed = cfg$plot_jitter_seed)
  save_figure(p, cfg, alps_name, png_size = c(11.0, 11.0))

  f_cpv <- as.formula(paste("cpv_composite_scaled ~", group_var, "+ age + eTIV + gender"))
  rlm_cpv <- MASS::rlm(f_cpv, data = d)
  print(summary(rlm_cpv))
  p_group <- anova_group_p(rlm_cpv, group_var)
  posthoc <- emm_contrasts_vs_control(rlm_cpv, group_var, direction = "greater")
  summ <- group_summary(d_plot, group_var, "cpv_composite_scaled")
  export_group_comparison(paste0(cpv_name, ".csv"), rlm_cpv, p_group, posthoc, summ, cfg)
  p <- plot_group_violin(d_plot, group_var, "cpv_composite_scaled", summ, posthoc$p_adjusted,
                         subtitle = test_subtitle(p_group, "f_group"),
                         colors = inflammation_colors, shapes = inflammation_shapes,
                         y_label = "CPV [Z-Score]", style = violin_style("subgroup"),
                         seed = cfg$plot_jitter_seed)
  save_figure(p, cfg, cpv_name, png_size = c(11.0, 11.0))
}

# Figure 2D: PC1-based groups
run_inflammation_grouping(
  d, "PC1_inv_scaled_groups_median",
  alps_name = "fig2d_alps_pc1_groups", cpv_name = "fig2d_cpv_pc1_groups")

# Figure 2E: PC3-based groups
run_inflammation_grouping(
  d, "PC3_scaled_groups_median",
  alps_name = "fig2e_alps_pc3_groups", cpv_name = "fig2e_cpv_pc3_groups")
