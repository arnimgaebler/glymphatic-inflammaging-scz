# -----------------------------------------------------------------------------
# config/config.R
# Purpose : Single place for all paths and analysis parameters of the R part of
#           the pipeline (in vivo cohort statistics, Figures 1-4 and 8C-D).
#           Paths can be overridden without editing this file:
#             - command line:  Rscript run_analysis.R --data <dir> --out <dir>
#             - environment :  GLYMPH_DATA_DIR, GLYMPH_OUTPUT_DIR
#           The study table can be replaced (sensitivity analyses, e.g. PRS without
#           missingness filter): Rscript run_analysis.R --imaging <file in data dir>
#           or environment GLYMPH_IMAGING_FILE.
# -----------------------------------------------------------------------------

#' Build the configuration list
#'
#' @param repo_root Path of the repository root.
#' @param data_dir Optional data directory (overrides default and environment).
#' @param output_dir Optional output directory (overrides default and environment).
#' @param figure_style Optional figure label style, "preprint" (default) or "brain"
#'   (overrides environment GLYMPH_FIGURE_STYLE).
#' @return A named list used by all analysis scripts.
make_config <- function(repo_root, data_dir = NULL, output_dir = NULL, figure_style = NULL) {
  if (is.null(figure_style)) {
    figure_style <- Sys.getenv("GLYMPH_FIGURE_STYLE", unset = "preprint")
  }
  figure_style <- match.arg(figure_style, c("preprint", "brain"))
  if (is.null(data_dir)) {
    data_dir <- Sys.getenv("GLYMPH_DATA_DIR", unset = file.path(repo_root, "data"))
  }
  if (is.null(output_dir)) {
    output_dir <- Sys.getenv("GLYMPH_OUTPUT_DIR", unset = file.path(repo_root, "results"))
  }

  list(
    data_dir   = data_dir,
    output_dir = output_dir,

    # Input files (see README, section "Data")
    files = list(
      imaging         = Sys.getenv("GLYMPH_IMAGING_FILE", unset = "all_data_0524_risk_allele_prs_callrate0.1.xlsx"),  # one row per subject (patients + controls);
                                                  # = all_data_0524.xlsx with the corrected 'rest' PRS (CHANGES.md Nr. 1)
                                                  # and all six PRS from risk-allele dosages (CHANGES.md Nr. 10),
                                                  # SNP and sample missingness < 0.1 (CHANGES.md Nr. 11)
      cpv_freesurfer  = "cpv_freesurfer.xlsx",    # FreeSurfer/GMM choroid plexus volumes, SAME ROW ORDER as imaging
      brain_age       = "bag_all_20260713.xlsx",  # brain age model output, matched by 'subject'
      dnam_patients   = "alldata_newDNAm_harmonised.csv",  # imaging table + DNAm age gap (in-house cohort)
      dnam_controls   = "controls_DNAm_harmonised.csv"     # external DNAm reference controls (GSE147740)
                                                  # *_harmonised: patients and controls preprocessed identically (CHANGES.md Nr. 6)
    ),

    # Peripheral inflammatory markers entering the PCA (Section 4.5)
    inflammation_markers = c("il6", "crp", "platelets", "leucocytes", "monocytes",
                             "neutrophils", "lymphocytes", "PIV", "SIRI", "SII",
                             "NLR", "MLR", "PLR"),

    # Covariates of no interest in the subgroup comparisons (Sections 4.4, 4.9, 4.10)
    covariates_imaging = c("age", "eTIV", "gender"),

    # Continuous models of Figures 2C/3B (patients): covariates, and predictors
    # whose hypothesised association with DTI-ALPS is POSITIVE (reversed
    # hypothesis, e.g. "lymphocytes"; none among the PCs and PRS analysed).
    covariates_continuous = " + age + eTIV + gender + haloperidol_dose",
    expected_positive_with_alps = character(0),

    # alldata_newDNAm.csv holds the in-house cohort in rows 1..188; the external
    # DNAm reference controls appended below start at this row (see 08_*.R).
    first_external_control_row = 189,

    # Age (years) at which group intercepts are compared in the age-regression
    # analyses of Figure 8C (brain age) and 8D (DNAm age).
    reference_age_brain_age = 18,
    reference_age_dnam_age  = 26,

    # Seed for the random horizontal jitter of data points in the figures only
    # (has no influence on any statistic).
    plot_jitter_seed = 1,

    # Statistics printed inside figures: "preprint" ("p = 2.4e-04") or "brain"
    # (journal style: italic P, "2.4 x 10^-4", stars *P <= 0.05/**0.01/***0.001).
    # Changes figure labels only; tables and text reports are identical.
    figure_style = figure_style
  )
}
