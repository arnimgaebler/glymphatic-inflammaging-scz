# -----------------------------------------------------------------------------
# 01_fig1cf_mixed_models.R
# Purpose : Group comparison of the DTI-ALPS index (Figure 1C) and the
#           composite choroid plexus volume (CPV, Figure 1F) between patients
#           with schizophrenia and controls, with hemisphere (laterality) as
#           within-subject factor (Sections 2.1 and 4.4).
#             - ALPS: linear mixed model (lmerTest), random intercept per subject
#             - CPV : robust linear mixed model (robustlmm::rlmer)
#           Fixed effects: group x hemisphere, eTIV (litres), gender, age (per 10 years).
#           One-sided p-values / 90% CIs for directed hypotheses, see below
#           (CPV: hemisphere tested two-sided).
# Input   : data/all_data_0524_rest_corrected.xlsx, data/cpv_freesurfer.xlsx
# Output  : results/figures/fig1c_alps_forest.{png,svg}, fig1f_cpv_forest.{png,svg}
#           results/tables/fig1c_alps_mixed_model.csv, fig1f_cpv_robust_mixed_model.csv
# Requires: readxl, dplyr, tidyr, lme4, lmerTest, robustlmm, parameters,
#           broom.mixed, car, ggplot2, patchwork, svglite
# -----------------------------------------------------------------------------

# ---- Data -------------------------------------------------------------------
df <- read_imaging_table(cfg)
df_fs <- read_freesurfer_cpv(cfg)
df_complete <- combine_by_row_position(df, df_fs)
df_complete <- add_tiv_normalised_freesurfer_cpv(df_complete)
df_complete$gender_factor <- factor(df_complete$gender_factor, levels = c("male", "female"))
df_complete$eTIV_liter <- df_complete$eTIV / 10^6
df_complete <- add_cpv_composite(df_complete)

# Long format: one row per subject and hemisphere
alps_long <- df_complete %>%
  tidyr::pivot_longer(cols = c(alps_l, alps_r), names_to = "alps_laterality_side",
                      values_to = "alps_laterality_value") %>%
  dplyr::mutate(alps_laterality_side = dplyr::case_when(
    alps_laterality_side == "alps_l" ~ "left",
    alps_laterality_side == "alps_r" ~ "right"))
alps_long$alps_laterality_side <- factor(alps_long$alps_laterality_side, levels = c("left", "right"))
alps_long <- alps_long %>% dplyr::mutate(age_10 = age / 10)       # effect per 10 years

cpv_long <- df_complete %>%
  tidyr::pivot_longer(cols = c(cpv_composite_scaled_l, cpv_composite_scaled_r),
                      names_to = "cpv_composite_scaled_laterality_side",
                      values_to = "cpv_composite_scaled_laterality_value") %>%
  dplyr::mutate(cpv_composite_scaled_laterality_side = dplyr::case_when(
    cpv_composite_scaled_laterality_side == "cpv_composite_scaled_l" ~ "left",
    cpv_composite_scaled_laterality_side == "cpv_composite_scaled_r" ~ "right")) %>%
  dplyr::mutate(age_10 = age / 10)

# ---- Figure 1C: DTI-ALPS, linear mixed model ----------------------------------
mm_alps <- lmerTest::lmer(
  alps_laterality_value ~ group * alps_laterality_side + eTIV_liter + gender_factor + age_10 +
    (1 | subject),
  data = alps_long)
print(summary(mm_alps))
print(car::Anova(mm_alps, type = 3))

alps_fixef <- broom.mixed::tidy(mm_alps, effects = "fixed", conf.int = TRUE, conf.level = 0.95) %>%
  dplyr::left_join(broom.mixed::tidy(mm_alps, effects = "fixed", conf.int = FALSE) %>%
                     dplyr::select(term, se = std.error), by = "term") %>%
  dplyr::filter(term != "(Intercept)")

# Directed (one-sided) hypotheses for ALPS: lower in SCZ, in the right
# hemisphere and with higher age (left-sided tests, 90% CI); gender and the
# other terms two-sided (95% CI).
alps_fixef <- alps_fixef %>%
  dplyr::mutate(p.value = dplyr::case_when(
    term %in% c("groupSZ", "alps_laterality_sideright", "age_10") ~
      one_sided_p(p.value, statistic, "less", zero_supports_h1 = TRUE),
    TRUE ~ p.value))

one_sided_terms <- c("groupSZ", "alps_laterality_sideright", "age_10")
alps_fixef <- alps_fixef %>%
  dplyr::mutate(
    conf.low  = dplyr::if_else(term %in% one_sided_terms, estimate - qnorm(0.95) * se, conf.low),
    conf.high = dplyr::if_else(term %in% one_sided_terms, estimate + qnorm(0.95) * se, conf.high))

alps_fixef <- alps_fixef %>%
  dplyr::mutate(term = rename_terms(term, c(
    "groupSZ" = "SCZ",
    "gender_factorfemale" = "Female",
    "alps_laterality_sideright" = "Right Side",
    "age_10" = "Age",
    "groupSZ:alps_laterality_sideright" = "SCZ: Right Side",
    "eTIV_liter" = "Intracranial Volume")))

write_result_table(list(
  result_rows("estimate", alps_fixef$estimate, alps_fixef$term),
  result_rows("se", alps_fixef$se, alps_fixef$term),
  result_rows("conf_low", alps_fixef$conf.low, alps_fixef$term),
  result_rows("conf_high", alps_fixef$conf.high, alps_fixef$term),
  result_rows("p_value", alps_fixef$p.value, alps_fixef$term)),
  "fig1c_alps_mixed_model.csv", cfg)

alps_plot_table <- alps_fixef %>%
  dplyr::mutate(term = factor(term, levels = c("Age", "Intracranial Volume", "SCZ: Right Side",
                                               "Right Side", "Female", "SCZ")),
                p_label = format_p_value(p.value), p_value = p.value) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p_label, p_value)
p <- forest_plot(alps_plot_table, title = "ALPS Mixed Model", y_limits = c(-0.5, 0.15))
save_figure(p, cfg, "fig1c_alps_forest", png_size = c(15.0, 9.4))

# ---- Figure 1F: composite CPV, robust linear mixed model -------------------------
m_rlmer <- robustlmm::rlmer(
  cpv_composite_scaled_laterality_value ~ group * cpv_composite_scaled_laterality_side +
    eTIV_liter + gender_factor + age_10 + (1 | subject),
  data = cpv_long, REML = FALSE)
print(summary(m_rlmer))

cpv_terms <- c("(Intercept)", "groupSZ", "gender_factorfemale",
               "cpv_composite_scaled_laterality_sideright",
               "groupSZ:cpv_composite_scaled_laterality_sideright", "age_10", "eTIV_liter")
cpv_fixef <- parameters::parameters(m_rlmer) %>%
  dplyr::filter(Parameter %in% cpv_terms) %>%
  dplyr::transmute(term = Parameter, estimate = Coefficient, se = SE,
                   conf.low = CI_low, conf.high = CI_high, p.value = p) %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::filter(!is.na(estimate), !is.na(se), !is.na(p.value)) %>%
  dplyr::mutate(statistic = estimate / se)

# Directed (one-sided) hypotheses for CPV: higher in SCZ and with higher age
# (right-sided tests, 90% CI). Hemisphere, gender and the other terms are
# two-sided (95% CI): the side of the CPV asymmetry depends on the segmentation
# method, so no direction is assumed.
one_sided_terms <- c("groupSZ", "age_10")
cpv_fixef <- cpv_fixef %>%
  dplyr::mutate(p.value = dplyr::case_when(
    term %in% one_sided_terms ~ one_sided_p(p.value, statistic, "greater", zero_supports_h1 = TRUE),
    TRUE ~ p.value))

cpv_fixef <- cpv_fixef %>%
  dplyr::mutate(
    conf.low  = dplyr::if_else(term %in% one_sided_terms, estimate - qnorm(0.95) * se, conf.low),
    conf.high = dplyr::if_else(term %in% one_sided_terms, estimate + qnorm(0.95) * se, conf.high))

cpv_fixef <- cpv_fixef %>%
  dplyr::mutate(term = rename_terms(term, c(
    "groupSZ" = "SCZ",
    "gender_factorfemale" = "Female",
    "cpv_composite_scaled_laterality_sideright" = "Right Side",
    "groupSZ:cpv_composite_scaled_laterality_sideright" = "SCZ: Right Side",
    "age_10" = "Age",
    "eTIV_liter" = "Intracranial Volume")))

write_result_table(list(
  result_rows("estimate", cpv_fixef$estimate, cpv_fixef$term),
  result_rows("se", cpv_fixef$se, cpv_fixef$term),
  result_rows("conf_low", cpv_fixef$conf.low, cpv_fixef$term),
  result_rows("conf_high", cpv_fixef$conf.high, cpv_fixef$term),
  result_rows("p_value", cpv_fixef$p.value, cpv_fixef$term)),
  "fig1f_cpv_robust_mixed_model.csv", cfg)

cpv_plot_table <- cpv_fixef %>%
  dplyr::mutate(term = factor(term, levels = c("Age", "Intracranial Volume", "SCZ: Right Side",
                                               "Right Side", "Female", "SCZ")),
                p_label = format_p_value(p.value), p_value = p.value) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p_label, p_value)
p <- forest_plot(cpv_plot_table, title = "CPV Mixed Model", y_limits = c(-0.4, 1.5))
save_figure(p, cfg, "fig1f_cpv_forest", png_size = c(15.0, 9.4))
