# -----------------------------------------------------------------------------
# 09_fig2c_3b_continuous_models.R
# Purpose : Continuous associations of DTI-ALPS (lm) and composite CPV (rlm) with
#           inflammation and genetic risk in patients (Figures 2C and 3B):
#             Figure 2C: PC1 (sign-inverted), PC2, PC3 of the inflammatory markers
#             Figure 3B: immune, aging and rest PRS; aging sub-pathway PRS
#                        (senescence, reactive oxygen species, genome maintenance)
#           Covariates: age, eTIV, gender, haloperidol-equivalent dose.
#           One-sided p-values (H1: lower ALPS / higher CPV), Benjamini-Hochberg
#           FDR within each marker and figure panel. Heatmaps show t values.
#           Samples: Figure 2C - patients with a value of the predictor;
#                    Figure 3B - patients with PRS (non-missing genomeMaintenance).
# Input   : data/all_data_0524_rest_corrected.xlsx (incl. the FreeSurfer/GMM CPV columns
#           cpv_fs_gmm_l, cpv_fs_gmm_r and cpv_mean)
# Output  : results/tables/fig2c_continuous_pc_models.csv,
#           fig3b_continuous_prs_models.csv, fig3b_continuous_prs_subpathway_models.csv
#           results/figures/fig2c_heatmap_legend.tiff, fig2c_heatmap_{alps,cpv}.tiff,
#           fig3b_heatmap_prs_{alps,cpv}.tiff, fig3b_heatmap_prs_subpathways_{alps,cpv}.tiff
# Requires: readxl, MASS, ggplot2, scales
# -----------------------------------------------------------------------------

#' Composite CPV as computed for Figures 2C/3B
#'
#' Same construction as add_cpv_composite() (z-scores of the deep-learning CPV
#' and of the eTIV-normalised FreeSurfer/GMM CPV, averaged and re-standardised),
#' but taken from the columns of the main table: cpv_mean, and the bihemispheric
#' GMM volume as cpv_fs_gmm_l + cpv_fs_gmm_r. Standardisation is across all rows.
#' @param d Main table.
#' @return Numeric vector.
cpv_composite_from_main_table <- function(d) {
  gmm_all_etiv <- (d$cpv_fs_gmm_l + d$cpv_fs_gmm_r) / d$eTIV
  as.numeric(scale((scale(d$cpv_mean) + scale(gmm_all_etiv)) / 2))
}

d <- as.data.frame(read_imaging_table(cfg))
d$ALPS <- d$alps_mean
d$CPV <- cpv_composite_from_main_table(d)
pcs <- add_inflammation_pcs(d, cfg$inflammation_markers)
d <- pcs$data
d$PC1_inv <- -d$PC1                         # higher = more inflammation
check_pc1_orientation(pcs$pca)

outcomes <- c("CPV", "ALPS")
fit <- function(data, predictors) {
  fit_continuous_marker_models(data, outcomes, predictors, cfg$covariates_continuous,
                               cfg$expected_positive_with_alps)
}

#' Write a result table and one heatmap per glymphatic marker
write_panel <- function(res, table_file, figure_prefix) {
  out <- res
  out$blood_index <- as.character(out$blood_index)
  write.csv(out, file.path(cfg$output_dir, "tables", table_file), row.names = FALSE)
  for (outcome in outcomes) {
    plot_t_value_heatmap(res[res$brain_index == outcome, ],
                         paste0(figure_prefix, "_", tolower(outcome), ".tiff"), cfg)
  }
}
dir.create(file.path(cfg$output_dir, "tables"), showWarnings = FALSE, recursive = TRUE)

patients <- d[d$group == "SZ", ]

# ---- Figure 2C: inflammation PCs -------------------------------------------------
res_pcs <- fit(patients, c("PC1_inv", "PC2", "PC3"))
res_pcs$blood_index <- factor(sub("PC1_inv", "PC1", res_pcs$blood_index), levels = c("PC1", "PC2", "PC3"))
print(res_pcs)
plot_t_value_heatmap(res_pcs[res_pcs$brain_index == "CPV", ], "fig2c_heatmap_legend.tiff", cfg,
                     height = 0.6, legend_only = TRUE)
write_panel(res_pcs, "fig2c_continuous_pc_models.csv", "fig2c_heatmap")

# ---- Figure 3B: pathway PRS and aging sub-pathways -------------------------------
patients_prs <- patients[!is.na(patients$genomeMaintenance), ]

res_prs <- fit(patients_prs, c("immune", "aging", "rest"))
res_prs$blood_index <- factor(res_prs$blood_index, levels = c("immune", "aging", "rest"),
                              labels = c("Immune", "Aging", "Rest"))
print(res_prs)
write_panel(res_prs, "fig3b_continuous_prs_models.csv", "fig3b_heatmap_prs")

res_sub <- fit(patients_prs, c("senescence", "reactiveOxygen", "genomeMaintenance"))
res_sub$blood_index <- factor(res_sub$blood_index,
                              levels = c("senescence", "reactiveOxygen", "genomeMaintenance"),
                              labels = c("SEN", "ROS", "GM"))
print(res_sub)
write_panel(res_sub, "fig3b_continuous_prs_subpathway_models.csv", "fig3b_heatmap_prs_subpathways")
