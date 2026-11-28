# -----------------------------------------------------------------------------
# R/plotting.R
# Purpose : Figure helpers: p-value labels, violin/box plots of the three-group
#           comparisons, age-regression scatter plots and forest plots.
# Requires: ggplot2, ggpubr, scales, patchwork, svglite, dplyr
# -----------------------------------------------------------------------------

#' Format p-values in the common figure style
#'
#' Three decimals; below 0.001 scientific notation with one decimal. Values in
#' [0.0495, 0.05) would round up to 0.050 and are shown as "< 0.050".
#' @param p Numeric vector of p-values.
#' @return Character vector such as "0.012", "2.5e-04", "< 0.050" (NA stays NA).
format_p_value <- function(p) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                ifelse(p >= 0.0495 & p < 0.05, "< 0.050", formatC(p, format = "f", digits = 3))))
}

#' Format p-values for figure labels
#' @param p Numeric vector of p-values.
#' @return Character vector such as "p = 0.012", "p = 3.1e-05", "p < 0.050".
format_p <- function(p) {
  s <- format_p_value(p)
  ifelse(startsWith(s, "<"), paste("p", s), paste("p =", s))
}

# ---- Figure label style ----------------------------------------------------------
# Two styles for the statistics printed INSIDE figures (text reports and tables
# are never affected):
#   "preprint" (default): "p = 2.4e-04", "Chisq(Group): p = ...", as in the preprint;
#   "brain"             : journal style of Brain - italic upper-case P, exponents as
#                         "2.4 x 10^-4", italic test statistics (chi^2, F, r) and
#                         significance stars *P <= 0.05, **P <= 0.01, ***P <= 0.001
#                         (violin brackets: exact P followed by the stars, e.g. "P = 0.004**").
# The style is set with `figure_style` in config/config.R or `--style brain` in
# run_analysis.R. In the "brain" style the labels are plotmath expressions.

#' Current figure label style ("preprint" or "brain")
figure_style <- function() getOption("glymph.figure_style", "preprint")

#' Is the Brain figure style active?
brain_style <- function() identical(figure_style(), "brain")

#' Displayed text of axis/tile labels: British spelling "Ageing" in the Brain style
#' (figure labels only - data, factor levels and result tables keep "Aging").
#' @param x Character vector of labels.
figure_text <- function(x) if (brain_style()) gsub("Aging", "Ageing", x, fixed = TRUE) else x

#' p-value as plotmath expression string in Brain style (number part only)
#' @param p Numeric vector.
#' @return Character vector such as '"0.012"' or '"2.4" %*% 10^-4' or '"0.050"'
#'   with a leading relation ('==' or '<').
p_value_plotmath <- function(p) {
  s <- format_p_value(p)
  vapply(s, function(v) {
    if (is.na(v)) return(NA_character_)
    if (startsWith(v, "<")) return(sprintf('< "%s"', sub("^< ", "", v)))
    if (grepl("e", v)) {
      parts <- strsplit(v, "e")[[1]]
      return(sprintf('== "%s" %%*%% 10^%d', parts[1], as.integer(parts[2])))
    }
    sprintf('== "%s"', v)
  }, character(1), USE.NAMES = FALSE)
}

#' p-value label for a figure ("p = 0.012" or italic(P) == "0.012")
#' @param p Numeric vector of p-values.
#' @return Character vector (plain text, or plotmath strings in Brain style).
figure_p_label <- function(p) {
  if (!brain_style()) return(format_p(p))
  paste0("italic(P) ", p_value_plotmath(p))
}

#' Label "<test>: p = ..." for figure subtitles
#' @param p p-value of the test.
#' @param test Test name as printed in the preprint style (e.g. "F-test (Group)").
#' @param brain_test Test name in Brain style as plotmath string
#'   (e.g. 'italic(F)*"-test (group)"'); defaults to the quoted preprint name.
#' @return Character label (plain text, or a plotmath string in Brain style).
figure_test_label <- function(p, test, brain_test = NULL) {
  if (!brain_style()) return(paste0(test, ": ", format_p(p)))
  if (is.null(brain_test)) brain_test <- sprintf('"%s"', test)
  paste0(brain_test, '*": "*', figure_p_label(p))
}

#' Turn a figure label into what ggplot2 needs (expression in Brain style)
#' @param label Character scalar from figure_p_label()/figure_test_label(), or NULL.
as_figure_label <- function(label) {
  if (is.null(label) || !brain_style()) return(label)
  parse(text = label)[[1]]
}

#' Brain-style significance stars for figures
#'
#' "***" / "**" / "*": FDR-corrected P <= 0.001 / 0.01 / 0.05; "(**)" / "(*)": only
#' the uncorrected one-sided P <= 0.01 / 0.05.
#' @param p_fdr,p_value Numeric vectors.
#' @return Character vector.
brain_significance_stars <- function(p_fdr, p_value) {
  ifelse(p_fdr <= 0.001, "***",
         ifelse(p_fdr <= 0.01, "**",
                ifelse(p_fdr <= 0.05, "*",
                       ifelse(p_value <= 0.01, "(**)",
                              ifelse(p_value <= 0.05, "(*)", "")))))
}

#' Significance stars of a single P-value (Brain style guide)
#'
#' "***" P <= 0.001, "**" P <= 0.01, "*" P <= 0.05, "" otherwise.
#' @param p Numeric vector.
#' @return Character vector.
p_value_stars <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p <= 0.001, "***", ifelse(p <= 0.01, "**", ifelse(p <= 0.05, "*", ""))))
}

#' Append significance stars to Brain-style P labels (plotmath), e.g. {italic(P) == "0.012"}*"*"
#'
#' The label is wrapped in invisible braces: without them, 10^-4*"***" would put the
#' stars into the exponent.
#' @param label Character vector from figure_p_label() (Brain style).
#' @param p Numeric vector of the same p-values.
add_p_stars <- function(label, p) {
  stars <- p_value_stars(p)
  ifelse(nzchar(stars), paste0('{', label, '}*"', stars, '"'), label)
}

# Test names of the figure subtitles in both styles
TEST_LABELS <- list(
  chisq_group = c(preprint = "Chisq(Group)",  brain = 'chi^2*"-test (group)"'),
  f_group     = c(preprint = "F-test (Group)", brain = 'italic(F)*"-test (group)"'),
  f_group2    = c(preprint = "F-Test(Group)",  brain = 'italic(F)*"-test (group)"'),
  full_vs_red = c(preprint = "LRT (null vs full)", brain = 'italic(F)*"-test (full vs reduced model)"')
)

#' Subtitle for a named test (see TEST_LABELS)
#' @param p p-value.
#' @param key Name in TEST_LABELS.
test_subtitle <- function(p, key) {
  lab <- TEST_LABELS[[key]]
  figure_test_label(p, lab[["preprint"]], lab[["brain"]])
}

#' Figure styles of the violin plots (font sizes, figure size, ...)
#'
#' "subgroup": Figures 2D/E and 3C-E; "medication": Figure 1D/G;
#' "aging": Figure 8C/D group comparisons.
#' @param name Style name.
#' @param axis_text_x Font size of the x axis labels.
#' @return list of style parameters.
violin_style <- function(name, axis_text_x = NULL) {
  s <- switch(name,
    subgroup = list(base_size = 20, title_size = 20, axis_title_size = 20, axis_text_size = 20,
                    axis_text_x = 20, axis_text_y = 20, jitter_size = 3.0, errorbar_lw = 0.6,
                    p_label_size = 7, y_accuracy = 0.1, pad = FALSE, family = "Arial",
                    width = 11.0, height = 11.0),
    medication = list(base_size = 20, title_size = 20, axis_title_size = 20, axis_text_size = 12,
                      axis_text_x = 12, axis_text_y = 20, jitter_size = 2.5, errorbar_lw = 0.6,
                      p_label_size = 7, y_accuracy = 0.1, pad = FALSE, family = "Arial",
                      width = 10.0, height = 8.9),
    aging = list(base_size = 10, title_size = 15, axis_title_size = 15, axis_text_size = 15,
                 axis_text_x = 15, axis_text_y = 15, jitter_size = 2.5, errorbar_lw = 0.7,
                 p_label_size = 5, y_accuracy = NULL, pad = TRUE, family = "Arial",
                 width = 8.2, height = 9.5),
    stop("unknown style ", name))
  if (!is.null(axis_text_x)) s$axis_text_x <- axis_text_x
  s$name <- name
  s
}

#' Violin + box plot of an outcome across control group and two patient subgroups
#'
#' Shows individual values (jittered), boxplots (median, IQR), group means with
#' 90% CIs and the post-hoc p-values of each subgroup vs. controls.
#' @param d data.frame without missing group.
#' @param group_var Group factor (first level = control group).
#' @param outcome Outcome column.
#' @param summ Output of group_summary().
#' @param p_contrasts Adjusted one-sided p-values (subgroup 1, subgroup 2 vs. control).
#' @param subtitle Subtitle text (overall group test).
#' @param colors,shapes Named vectors (names = factor levels).
#' @param y_label Y axis title.
#' @param style Output of violin_style().
#' @param x_labels Optional named vector of x tick labels.
#' @param seed Seed for the jitter.
#' @return ggplot object.
plot_group_violin <- function(d, group_var, outcome, summ, p_contrasts, subtitle,
                              colors, shapes, y_label, style, x_labels = NULL, seed = 1) {
  levs <- levels(d[[group_var]])
  y_min <- min(d[[outcome]], na.rm = TRUE)
  y_max <- max(d[[outcome]], na.rm = TRUE)
  y_range <- y_max - y_min
  if (y_range == 0) y_range <- 1
  if (isTRUE(style$pad)) {                 # extra space so that violins are not clipped
    y_min <- y_min - 0.08 * y_range
    y_max <- y_max + 0.05 * y_range
  }
  pair_df <- data.frame(group1 = levs[1], group2 = levs[-1], p = p_contrasts,
                        stringsAsFactors = FALSE)
  # Brain style, medication panels (Fig. 1D/G, low figure): the upper bracket ran through the label
  # of the lower one -> move it up.
  upper <- if (brain_style() && identical(style$name, "medication")) 0.30 else 0.21
  pair_df$y.position <- c(y_max + 0.05 * y_range, y_max + upper * y_range)
  pair_df$p_label <- figure_p_label(pair_df$p)
  if (brain_style()) pair_df$p_label <- add_p_stars(pair_df$p_label, pair_df$p)
  y_upper_limit <- y_max + (upper + 0.03) * y_range

  set.seed(seed)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[group_var]], y = .data[[outcome]],
                                       fill = .data[[group_var]])) +
    ggplot2::geom_violin(trim = FALSE, alpha = 0.25, color = NA) +
    ggplot2::geom_jitter(ggplot2::aes(color = .data[[group_var]], shape = .data[[group_var]]),
                         width = 0.12, size = style$jitter_size, alpha = 0.7, show.legend = FALSE) +
    ggplot2::geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 1, color = "black") +
    ggplot2::geom_errorbar(data = summ,
                           ggplot2::aes(x = .data[[group_var]], y = mean, ymin = ci_low, ymax = ci_high),
                           width = 0.08, inherit.aes = FALSE, color = "black",
                           linewidth = style$errorbar_lw) +
    ggplot2::geom_point(data = summ, ggplot2::aes(x = .data[[group_var]], y = mean),
                        inherit.aes = FALSE, shape = 23, size = 2.5, fill = "white", color = "black") +
    (if (brain_style()) {
      # stat_pvalue_manual() does not pass `type` on, so the plotmath labels go to geom_bracket()
      ggpubr::geom_bracket(xmin = pair_df$group1, xmax = pair_df$group2,
                           y.position = pair_df$y.position, label = pair_df$p_label,
                           type = "expression", tip.length = 0.01, size = 0.4,
                           label.size = style$p_label_size, color = "black", inherit.aes = FALSE)
    } else {
      ggpubr::stat_pvalue_manual(pair_df, label = "p_label", xmin = "group1", xmax = "group2",
                                 y.position = "y.position", tip.length = 0.01, bracket.size = 0.4,
                                 hide.ns = FALSE, size = style$p_label_size, color = "black")
    }) +
    ggplot2::scale_fill_manual(values = colors, name = "Group") +
    ggplot2::scale_color_manual(values = colors, guide = "none") +
    ggplot2::scale_shape_manual(values = shapes)
  if (!is.null(style$y_accuracy)) {
    p <- p + ggplot2::scale_y_continuous(labels = scales::label_number(accuracy = style$y_accuracy))
  }
  if (!is.null(x_labels)) p <- p + ggplot2::scale_x_discrete(labels = x_labels)
  # Brain style: the subtitle ("F-test (group): P = 3.9 x 10^-5") is wider than in the preprint
  # style; centre it over the whole figure and set it 10% smaller so that it is not cut off.
  subtitle_size <- if (brain_style()) 0.9 * style$title_size else style$title_size
  p <- p +
    ggplot2::coord_cartesian(ylim = c(y_min, y_upper_limit), clip = "off") +
    ggplot2::labs(x = NULL, y = y_label, subtitle = as_figure_label(subtitle)) +
    ggplot2::theme_classic(base_size = style$base_size, base_family = style$family) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(size = style$title_size, hjust = 0.5, face = "bold", color = "black"),
      plot.subtitle = ggplot2::element_text(size = subtitle_size, hjust = 0.5, color = "black"),
      axis.title = ggplot2::element_text(size = style$axis_title_size, color = "black"),
      axis.text = ggplot2::element_text(color = "black", size = style$axis_text_size),
      axis.text.x = ggplot2::element_text(size = style$axis_text_x),
      axis.text.y = ggplot2::element_text(size = style$axis_text_y),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = 1.2),
      axis.ticks.length = grid::unit(2, "mm"),
      axis.line = ggplot2::element_line(color = "black", linewidth = 1.2),
      plot.margin = ggplot2::margin(5, 10, 5, 5)
    )
  if (brain_style()) p <- p + ggplot2::theme(plot.title.position = "plot")
  p
}

#' Save a figure panel as PNG (ggsave, size in cm) and SVG (svglite, size in inches)
#'
#' Writes <name>.png and <name>.svg. The sizes are those of the original figures
#' (note: svglite sizes are in inches, ggsave sizes in cm).
#' @param p ggplot object.
#' @param cfg Configuration list.
#' @param name File name without extension, e.g. "fig1c_alps_forest".
#' @param png_size,svg_size c(width, height).
save_figure <- function(p, cfg, name, png_size = c(11, 11), svg_size = png_size) {
  ggplot2::ggsave(filename = figure_path(cfg, paste0(name, ".png")), plot = p, width = png_size[1],
                  height = png_size[2], units = "cm", dpi = 600)
  svglite::svglite(figure_path(cfg, paste0(name, ".svg")), width = svg_size[1], height = svg_size[2],
                   fix_text_size = FALSE)
  print(p)
  grDevices::dev.off()
  invisible(NULL)
}

#' Scatter plot of predicted (brain or DNAm) age vs. chronological age per group
#' @param d data.frame.
#' @param x,y Column names (chronological age, predicted age).
#' @param group_var Group factor.
#' @param groups Group labels in drawing order (control first).
#' @param colors Named colour vector.
#' @param legend_breaks Legend order.
#' @param subtitle Subtitle (likelihood-ratio / F test of the full model).
#' @param y_label Y axis title.
#' @param reference_age Position of the dashed vertical line (intercept comparison).
#' @param band_alpha Transparency of the CI bands (NULL = ggplot default).
#' @return ggplot object.
plot_age_regression <- function(d, x, y, group_var, groups, colors, legend_breaks,
                                subtitle, y_label, reference_age, band_alpha = NULL) {
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data[[y]])) +
    ggplot2::geom_vline(xintercept = reference_age, linetype = "dashed", color = "black",
                        linewidth = 0.8)
  for (g in groups) {
    p <- p +
      ggplot2::geom_point(data = d[d[[group_var]] == g & !is.na(d[[group_var]]), ],
                          ggplot2::aes(colour = !!g), shape = if (g == "CTR") 17 else 15, size = 2.5)
    smooth_args <- list(data = d[d[[group_var]] == g & !is.na(d[[group_var]]), ],
                        mapping = ggplot2::aes(colour = !!g, fill = !!g),
                        method = "lm", formula = y ~ x, se = TRUE, linewidth = 1.8,
                        show.legend = TRUE)
    if (!is.null(band_alpha)) smooth_args$alpha <- band_alpha
    p <- p + do.call(ggplot2::geom_smooth, smooth_args)
  }
  p +
    ggplot2::labs(subtitle = as_figure_label(subtitle), x = "Age [y]", y = y_label,
                  colour = "Group", fill = "Group") +
    ggplot2::scale_colour_manual(values = colors, breaks = legend_breaks,
                                 guide = ggplot2::guide_legend(override.aes = list(
                                   fill = NA, alpha = 1, size = 3, linewidth = 1.2))) +
    ggplot2::scale_fill_manual(values = colors, breaks = legend_breaks, guide = "none") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      legend.position = "inside", legend.position.inside = c(0.05, 1),
      legend.justification = c(0, 1), legend.text = ggplot2::element_text(size = 10),
      legend.title = ggplot2::element_blank(),
      legend.key = ggplot2::element_rect(fill = NA, colour = NA),
      plot.title = ggplot2::element_text(hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      axis.title = ggplot2::element_text(size = 15, color = "black"),
      axis.text = ggplot2::element_text(color = "black", size = 15),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = 1.0),
      axis.ticks.length = grid::unit(2, "mm"),
      axis.line = ggplot2::element_line(color = "black", linewidth = 1.0)
    )
}

#' Forest plot of fixed effects with a p-value column
#' @param model_table data.frame with term, estimate, conf.low, conf.high, p_label.
#' @param title Plot title.
#' @param pval_title Title of the p-value column.
#' @param y_limits Limits of the estimate axis. Applied as zoom (coord), so a
#'   confidence interval that reaches beyond them is cut at the panel edge
#'   instead of being dropped.
#' @return patchwork object.
forest_plot <- function(model_table, title = "", pval_title = "p-value", y_limits = c(-0.5, 0.15)) {
  center_title <- ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5),
                                 plot.subtitle = ggplot2::element_text(hjust = 0.5))
  p_forest <- ggplot2::ggplot(model_table, ggplot2::aes(x = term, y = estimate)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = conf.low, ymax = conf.high), width = 0.2, linewidth = 0.6) +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.6) +
    ggplot2::coord_flip(ylim = y_limits, clip = "on") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.05)) +
    ggplot2::theme_bw(base_size = 16) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black", linewidth = 1.2),
      plot.margin = ggplot2::margin(t = 2, r = 2, b = 2, l = 12, unit = "mm"),
      axis.text.y = ggplot2::element_text(size = 12, colour = "black"),
      axis.text.x = ggplot2::element_text(size = 12, colour = "black")
    ) +
    ggplot2::ylab("parameter estimate") + ggplot2::xlab(NULL) +
    ggplot2::labs(title = title) + center_title
  if (brain_style()) {          # numbers as "2.4 x 10^-4" (plotmath), column title "P-value"
    model_table$p_label <- sub("^(==|<) ", "", p_value_plotmath(model_table$p_value))
    model_table$p_label <- ifelse(startsWith(p_value_plotmath(model_table$p_value), "<"),
                                  paste0('"<"~', model_table$p_label), model_table$p_label)
    pval_title <- quote(italic(P) * "-value")
  }
  # Brain style: "8.3 x 10^-4" is wider than "8.3e-04" - left-align the p-values in a wider
  # column so that they neither run into the forest panel nor stand out of line.
  label_y <- if (brain_style()) 0.55 else 1
  label_hjust <- if (brain_style()) 0 else 1
  p_pvals <- ggplot2::ggplot(model_table, ggplot2::aes(x = term, y = label_y)) +
    ggplot2::geom_text(ggplot2::aes(label = p_label), size = 6, hjust = label_hjust, parse = brain_style()) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_y_continuous(limits = c(0.5, 1.5), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::theme_void(base_size = 16) +
    ggplot2::theme(plot.margin = ggplot2::margin(t = 2, r = 8, b = 2, l = 2, unit = "mm")) +
    ggplot2::labs(title = pval_title) + ggplot2::ylab(NULL) + ggplot2::xlab(NULL) + center_title
  widths <- if (brain_style()) c(3.4, 1.6) else c(4, 1)
  p_forest + p_pvals + patchwork::plot_layout(widths = widths)
}

#' T-value heatmap of the continuous models (Figures 2C and 3B)
#'
#' One row per glymphatic marker, one column per predictor; tiles coloured by
#' the t value (squished to `fill_limits`), labelled with significance stars.
#' Saved as 300 dpi image (ggsave, size in inches).
#' @param res Result of fit_continuous_marker_models() (one or more markers).
#' @param file Output file name (in results/figures), or NULL.
#' @param cfg Configuration list.
#' @param width,height Size in inches.
#' @param show_legend Draw the colour legend (on top).
#' @param legend_only Save only the colour legend (implies show_legend).
#' @param fill_limits Range of the colour scale.
#' @param plot_margin ggplot2 margin.
#' @return ggplot object (invisibly).
plot_t_value_heatmap <- function(res, file, cfg, width = 3.5, height = 1, show_legend = FALSE,
                                 legend_only = FALSE,
                                 fill_limits = c(-3, 3),
                                 plot_margin = ggplot2::margin(0, 5.5, 10, 5.5, "pt")) {
  if (brain_style()) res$star <- brain_significance_stars(res$p_fdr, res$p_value)
  text_black <- function(size, angle = 0) {
    ggplot2::element_text(family = "Arial", size = size, color = "black", angle = angle,
                          hjust = 0.5, vjust = 0.5)
  }
  p <- ggplot2::ggplot(res, ggplot2::aes(x = blood_index, y = brain_index, fill = t_value)) +
    ggplot2::geom_tile(width = 1, height = 1) +
    ggplot2::scale_fill_gradientn(
      colours = c("#2C4C7A", "#A1B4D1", "#F5F5F5", "#FFE38C", "#FFAB6B", "#FF6B9D", "#C14A8F"),
      values = scales::rescale(c(-3, -1.5, 0, 0.8, 1.5, 2.2, 2.7, 3)),
      limits = fill_limits, oob = scales::squish, name = "") +
    ggplot2::geom_text(ggplot2::aes(label = star), color = "black", size = 6) +
    ggplot2::theme_minimal() +
    ggplot2::labs(x = "", y = "") +
    ggplot2::scale_x_discrete(expand = c(0, 0), position = "top", labels = figure_text) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::theme(
      legend.position = if (show_legend || legend_only) "top" else "none",
      axis.text.x = text_black(16), axis.text.y = text_black(16, angle = 90),
      legend.text = text_black(14), legend.title = text_black(16),
      axis.title = ggplot2::element_text(color = "black"),
      axis.ticks = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
      plot.margin = plot_margin)
  if (legend_only) {
    p <- ggpubr::as_ggplot(ggpubr::get_legend(p))
  } else if (!show_legend) {
    p <- p + ggplot2::guides(fill = "none")
  }
  if (!is.null(file)) {
    ggplot2::ggsave(filename = figure_path(cfg, file), plot = p, width = width, height = height,
                    bg = "transparent", dpi = 300)
  }
  invisible(p)
}
