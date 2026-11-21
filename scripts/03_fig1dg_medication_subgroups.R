# -----------------------------------------------------------------------------
# 03_fig1dg_medication_subgroups.R
# Purpose : Controls vs. patients with (SCZ AP+) and without (SCZ AP-)
#           antipsychotic treatment (haloperidol-equivalent dose > 0 vs. == 0).
#             Figure 1D - DTI-ALPS: linear model with HC3 robust standard errors,
#               Wald chi-square test of the group effect, estimated-marginal-
#               means contrasts vs. controls, one-sided (lower ALPS), FDR.
#             Figure 1G - composite CPV: robust linear model (MASS::rlm),
#               Wald-type F test, emmeans contrasts vs. controls, one-sided
#               (higher CPV), FDR.
#           Covariates: age, eTIV, gender.
# Input   : data/all_data_0524_rest_corrected.xlsx, data/cpv_freesurfer.xlsx
# Output  : results/figures/fig1d_alps_medication.{png,svg}, fig1g_cpv_medication.{png,svg}
#           results/tables/fig1d_alps_medication.csv, fig1g_cpv_medication.csv
# Requires: MASS, car, sandwich, emmeans, dplyr, ggplot2, ggpubr, svglite
# -----------------------------------------------------------------------------

prepared <- prepare_in_vivo_data(cfg)
d <- prepared$data
d$medicated_groups <- medication_groups(d)
d_plot <- drop_missing_group(d, "medicated_groups")

medication_colors <- c("CTR" = "lightgray", "SCZ\nAP+" = "mediumorchid2", "SCZ\nAP-" = "#8B0000")
medication_shapes <- c("CTR" = 17, "SCZ\nAP+" = 15, "SCZ\nAP-" = 15)

# ---- Figure 1D: DTI-ALPS ------------------------------------------------------
lm_alps <- lm(alps ~ medicated_groups + age + eTIV + gender, data = d)
print(summary(lm_alps))
V_HC3 <- sandwich::vcovHC(lm_alps, type = "HC3")       # unequal variances across groups
posthoc <- emm_contrasts_vs_control(lm_alps, "medicated_groups", direction = "less",
                                    vcov_matrix = V_HC3)
p_group <- wald_group_p(lm_alps, "medicated_groups", V_HC3)
summ <- group_summary(d_plot, "medicated_groups", "alps")
export_group_comparison("fig1d_alps_medication.csv", lm_alps, p_group, posthoc, summ, cfg)

p <- plot_group_violin(d_plot, "medicated_groups", "alps", summ, posthoc$p_adjusted,
                       subtitle = test_subtitle(p_group, "chisq_group"),
                       colors = medication_colors, shapes = medication_shapes, y_label = "ALPS",
                       style = violin_style("medication"), seed = cfg$plot_jitter_seed)
save_figure(p, cfg, "fig1d_alps_medication", png_size = c(10.0, 8.9))

# ---- Figure 1G: composite CPV ---------------------------------------------------
rlm_cpv <- MASS::rlm(cpv_composite_scaled ~ medicated_groups + age + eTIV + gender, data = d)
print(summary(rlm_cpv))
posthoc <- emm_contrasts_vs_control(rlm_cpv, "medicated_groups", direction = "greater")
p_group <- anova_group_p(rlm_cpv, "medicated_groups")
summ <- group_summary(d_plot, "medicated_groups", "cpv_composite_scaled")
export_group_comparison("fig1g_cpv_medication.csv", rlm_cpv, p_group, posthoc, summ, cfg)

p <- plot_group_violin(d_plot, "medicated_groups", "cpv_composite_scaled", summ, posthoc$p_adjusted,
                       subtitle = test_subtitle(p_group, "f_group2"),
                       colors = medication_colors, shapes = medication_shapes,
                       y_label = "CPV [Z-Score]", style = violin_style("medication"),
                       seed = cfg$plot_jitter_seed)
save_figure(p, cfg, "fig1g_cpv_medication", png_size = c(10.0, 8.9))
