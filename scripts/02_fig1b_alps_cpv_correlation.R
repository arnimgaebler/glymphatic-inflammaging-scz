# -----------------------------------------------------------------------------
# 02_fig1b_alps_cpv_correlation.R
# Purpose : Scatter plot of the bihemispheric DTI-ALPS index against the
#           composite CPV with Pearson correlations per group (Figure 1B).
# Input   : data/all_data_0524_rest_corrected.xlsx, data/cpv_freesurfer.xlsx
# Output  : results/figures/fig1b_alps_cpv_scatter.{png,svg}
#           results/tables/fig1b_alps_cpv_correlation.csv (r, p, df; whole sample and per group)
# Requires: readxl, dplyr, ggplot2, ggpubr, svglite
# -----------------------------------------------------------------------------

df <- read_imaging_table(cfg)
df_fs <- read_freesurfer_cpv(cfg)
df_complete <- combine_by_row_position(df, df_fs)
df_complete <- add_tiv_normalised_freesurfer_cpv(df_complete)
df_complete <- add_cpv_composite(df_complete)
df_complete$group[df_complete$group == "SZ"] <- "SCZ"
df_complete$group[df_complete$group == "HC"] <- "CTR"
names(df_complete) <- make.names(names(df_complete), unique = TRUE)
df_plot <- df_complete %>% dplyr::filter(group %in% c("SCZ", "CTR"))

# Pearson correlation across the whole sample (the statistic drawn in the
# figure, reported in Section 2.1) and within each group
rows <- list()
for (g in c("ALL", "SCZ", "CTR")) {
  s <- if (g == "ALL") df_plot else df_plot[df_plot$group == g, ]
  ct <- cor.test(s$cpv_composite_scaled, s$alps_mean, method = "pearson")
  if (g == "ALL") ct_all <- ct
  rows <- c(rows, list(result_rows("r", ct$estimate, g), result_rows("p", ct$p.value, g),
                       result_rows("df", ct$parameter, g)))
}
write_result_table(rows, "fig1b_alps_cpv_correlation.csv", cfg)

# Whole-sample correlation label in the common p-value style; drawn inside the
# panel (right-aligned) so that it is not clipped
p_text <- format_p_value(ct_all$p.value)
cor_label <- if (brain_style()) {      # Brain: italic r and P, exponent as "x 10^-k"
  sprintf('italic(r) == "%s" * "," ~ italic(P) %s',
          formatC(ct_all$estimate, format = "f", digits = 2), p_value_plotmath(ct_all$p.value))
} else {
  sprintf('italic(R) == "%s" * "," ~ italic(p) %s "%s"',
          formatC(ct_all$estimate, format = "f", digits = 2),
          if (startsWith(p_text, "<")) "<" else "==", sub("^< ", "", p_text))
}

group_colors <- c("SCZ" = "mediumorchid", "CTR" = "lightgray")
p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = cpv_composite_scaled, y = alps_mean)) +
  ggplot2::geom_point(data = ~ dplyr::filter(.x, group == "SCZ"), ggplot2::aes(colour = "SCZ"),
                      shape = 15, size = 2.5) +
  ggplot2::geom_smooth(data = ~ dplyr::filter(.x, group == "SCZ"),
                       ggplot2::aes(colour = "SCZ", fill = "SCZ"), method = "lm", formula = y ~ x,
                       se = TRUE, linewidth = 1.8, show.legend = TRUE) +
  ggplot2::geom_point(data = ~ dplyr::filter(.x, group == "CTR"), ggplot2::aes(colour = "CTR"),
                      shape = 17, size = 2.5) +
  ggplot2::geom_smooth(data = ~ dplyr::filter(.x, group == "CTR"),
                       ggplot2::aes(colour = "CTR", fill = "CTR"), method = "lm", formula = y ~ x,
                       se = TRUE, linewidth = 1.8, show.legend = TRUE) +
  ggplot2::annotate("text", x = Inf, y = Inf, label = cor_label, parse = TRUE, size = 6,
                    hjust = 1.0, vjust = 1.0) +
  ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
  ggplot2::labs(x = "CPV [Z-Score]", y = "ALPS", colour = "Group") +
  ggplot2::scale_colour_manual(values = group_colors, breaks = c("SCZ", "CTR"),
                               guide = ggplot2::guide_legend(override.aes = list(
                                 size = 3, linewidth = 1.2, alpha = 1, fill = NA))) +
  ggplot2::scale_fill_manual(values = group_colors, breaks = c("SCZ", "CTR"), guide = "none") +
  ggplot2::guides(fill = "none") +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(
    legend.position = "top", legend.text = ggplot2::element_text(size = 20),
    legend.title = ggplot2::element_blank(),
    legend.key = ggplot2::element_rect(fill = NA, colour = NA),
    plot.title = ggplot2::element_text(hjust = 0.5),
    axis.title = ggplot2::element_text(size = 20, color = "black"),
    axis.text = ggplot2::element_text(color = "black", size = 15),
    axis.ticks = ggplot2::element_line(color = "black", linewidth = 1.2),
    axis.ticks.length = grid::unit(2, "mm"),
    axis.line = ggplot2::element_line(color = "black", linewidth = 1.2))

save_figure(p, cfg, "fig1b_alps_cpv_scatter", png_size = c(9.6, 9.4))
