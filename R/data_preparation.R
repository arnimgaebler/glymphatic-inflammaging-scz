# -----------------------------------------------------------------------------
# R/data_preparation.R
# Purpose : Reading the study tables and deriving the analysis variables that
#           are shared by several figures: composite choroid plexus volume
#           (CPV), principal components of the inflammatory markers, median-
#           split subgroups, brain age and DNA methylation age data.
# Requires: readxl, readr
# -----------------------------------------------------------------------------

#' Read the main in vivo table (one row per subject)
#'
#' Expected columns include: subject, group ("SZ" = patients, "HC" = controls),
#' age, gender (numeric), gender_factor ("male"/"female"), eTIV, alps_mean,
#' alps_l, alps_r, cpv, cpv_l, cpv_r, the inflammatory markers listed in
#' cfg$inflammation_markers, haloperidol_dose, bacs_total and the pathway PRS
#' (immune, aging, reactiveOxygen, ...).
#' @param cfg Configuration list (config/config.R).
#' @return A tibble.
read_imaging_table <- function(cfg) {
  readxl::read_excel(file.path(cfg$data_dir, cfg$files$imaging))
}

#' Read the FreeSurfer / Gaussian-mixture-model CPV table
#'
#' Must have the SAME ROW ORDER as the main table: the two tables are combined
#' by position, as in the analyses reported in the paper.
#' @param cfg Configuration list.
#' @return A tibble with cpv_fs_all, cpv_fs_gmm_all, cpv_fs_l, cpv_fs_gmm_l,
#'   cpv_fs_r, cpv_fs_gmm_r.
read_freesurfer_cpv <- function(cfg) {
  readxl::read_xlsx(file.path(cfg$data_dir, cfg$files$cpv_freesurfer))
}

#' Combine the main table and the FreeSurfer CPV table column-wise (by row position)
#'
#' Stops if both tables contain a 'subject' column whose entries do not agree
#' row by row (verified to agree for the study data).
#' @param df Main table.
#' @param df_fs FreeSurfer CPV table.
#' @return data.frame from cbind(df, df_fs).
combine_by_row_position <- function(df, df_fs) {
  if (nrow(df) != nrow(df_fs)) {
    stop("Imaging table and FreeSurfer CPV table have different numbers of rows.")
  }
  if ("subject" %in% names(df) && "subject" %in% names(df_fs) &&
      !isTRUE(all(as.character(df$subject) == as.character(df_fs$subject)))) {
    stop("Row order of cpv_freesurfer.xlsx does not match the imaging table (column 'subject'); ",
         "the tables are combined by row position, so both must list the subjects in the same order.")
  }
  cbind(df, df_fs)
}

#' Normalise the FreeSurfer/GMM CPV columns by total intracranial volume (eTIV)
#'
#' Adds <column>_etiv for the six FreeSurfer/GMM CPV columns.
#' @param d data.frame containing cpv_fs_* and eTIV.
#' @return d with additional *_etiv columns.
add_tiv_normalised_freesurfer_cpv <- function(d) {
  cols <- c("cpv_fs_all", "cpv_fs_gmm_all",
            "cpv_fs_l", "cpv_fs_gmm_l",
            "cpv_fs_r", "cpv_fs_gmm_r")
  for (col in cols) {
    d[[paste0(col, "_etiv")]] <- d[[col]] / d$eTIV
  }
  d
}

#' Composite CPV index (Section 4.4)
#'
#' The deep-learning CPV (columns cpv, cpv_l, cpv_r) and the TIV-normalised
#' FreeSurfer/GMM CPV (cpv_fs_gmm_*_etiv) are z-standardised across all rows,
#' averaged, and the average is z-standardised again. Computed for the
#' bihemispheric volume and for each hemisphere. For the hemispheres, left and
#' right are standardised JOINTLY (one mean and SD over both hemispheres), so
#' that a difference between the hemispheres is preserved (Figure 1F).
#' @param d data.frame with cpv, cpv_l, cpv_r and cpv_fs_gmm_{all,l,r}_etiv.
#' @return d with cpv_composite_scaled, cpv_composite_scaled_l, cpv_composite_scaled_r
#'   (and the intermediate z-scores).
add_cpv_composite <- function(d) {
  gmm_lr <- scale_jointly(d$cpv_fs_gmm_l_etiv, d$cpv_fs_gmm_r_etiv)
  cpv_lr <- scale_jointly(d$cpv_l, d$cpv_r)
  d$cpv_fs_gmm_l_etiv_scaled   <- gmm_lr$left
  d$cpv_fs_gmm_r_etiv_scaled   <- gmm_lr$right
  d$cpv_fs_gmm_all_etiv_scaled <- scale(d$cpv_fs_gmm_all_etiv)
  d$cpv_l_scaled <- cpv_lr$left
  d$cpv_r_scaled <- cpv_lr$right
  d$cpv_scaled   <- scale(d$cpv)
  composite_lr <- scale_jointly((d$cpv_l_scaled + d$cpv_fs_gmm_l_etiv_scaled) / 2,
                                (d$cpv_r_scaled + d$cpv_fs_gmm_r_etiv_scaled) / 2)
  d$cpv_composite_scaled_l <- composite_lr$left
  d$cpv_composite_scaled_r <- composite_lr$right
  d$cpv_composite_scaled   <- scale((d$cpv_scaled + d$cpv_fs_gmm_all_etiv_scaled) / 2)
  d
}

#' z-standardise a left and a right hemisphere measure with a common mean and SD
#'
#' @param left,right Numeric vectors (one value per subject).
#' @return list(left, right) of z-scores; mean and SD are taken over both
#'   hemispheres pooled (missing values ignored).
scale_jointly <- function(left, right) {
  pooled <- c(left, right)
  m <- mean(pooled, na.rm = TRUE)
  s <- sd(pooled, na.rm = TRUE)
  list(left = (left - m) / s, right = (right - m) / s)
}

#' Principal component analysis of the peripheral inflammatory markers (Section 2.2)
#'
#' PCA (centred and scaled, stats::prcomp) on all rows with complete marker
#' data (patients only - no blood data exist for controls). Component scores
#' are merged back to all rows (NA for rows without complete marker data).
#' @param df data.frame / tibble with the marker columns.
#' @param markers Character vector of marker column names.
#' @return list(data = df with id and PC1..PCk, pca = prcomp object,
#'   pca_input = data used for the PCA).
add_inflammation_pcs <- function(df, markers) {
  df$id <- seq_len(nrow(df))
  df_cc <- df[complete.cases(df[, markers]), ]
  df_cc <- df_cc[sapply(df_cc, is.numeric)]
  pca <- prcomp(df_cc[, markers], center = TRUE, scale. = TRUE)
  scores <- data.frame(id = df_cc$id, pca$x)
  df_out <- merge(df, scores, by = "id", all.x = TRUE, sort = FALSE)
  df_out <- df_out[order(df_out$id), ]
  list(data = df_out, pca = pca, pca_input = df_cc[, markers])
}

#' Prepare the in vivo analysis table used by Figures 1D/G, 2 and 3
#'
#' Reads the main and FreeSurfer tables, adds the composite CPV, the
#' inflammation PCs and the derived variables used as grouping variables.
#' @param cfg Configuration list.
#' @return list(data = analysis data.frame, pca = prcomp object, pca_input = PCA input).
prepare_in_vivo_data <- function(cfg) {
  df <- read_imaging_table(cfg)
  df_fs <- read_freesurfer_cpv(cfg)
  df_complete <- combine_by_row_position(df, df_fs)
  df_complete <- add_tiv_normalised_freesurfer_cpv(df_complete)
  df_complete <- add_cpv_composite(df_complete)
  df$cpv_composite_scaled <- df_complete$cpv_composite_scaled

  pcs <- add_inflammation_pcs(df, cfg$inflammation_markers)
  d <- pcs$data
  d$alps <- d$alps_mean                       # bihemispheric DTI-ALPS index
  d$PC1_inv <- d$PC1 * -1                     # sign flip: higher = more inflammation
  d$PC1_inv_scaled <- scale(d$PC1_inv, center = TRUE)
  d$PC3_scaled <- scale(d$PC3, center = TRUE)

  check_pc1_orientation(pcs$pca)
  stop_if_controls_have_values(d, c("PC1", "immune", "aging", "reactiveOxygen"))
  list(data = d, pca = pcs$pca, pca_input = pcs$pca_input)
}

#' Check the sign convention behind PC1_inv = -PC1
#'
#' The sign of a principal component is arbitrary and may differ between
#' LAPACK/BLAS builds. The analyses invert PC1 so that higher values mean more
#' inflammation; this holds when the raw PC1 loads negatively on the
#' neutrophil-lymphocyte ratio (as in the study data). Warns otherwise, because
#' the inflammation subgroups would then be swapped.
#' @param pca prcomp object.
check_pc1_orientation <- function(pca) {
  if ("NLR" %in% rownames(pca$rotation) && pca$rotation["NLR", "PC1"] > 0) {
    warning("PC1 loads positively on NLR: PC1_inv = -PC1 would mean LESS inflammation. ",
            "Check the PCA sign before interpreting the inflammation subgroups.")
  }
}

#' Assertion: controls must not carry values of a patient-only split variable
#'
#' The median-split groupings of Figures 2 and 3 assume that controls have NA
#' in the split variable (no blood / no PRS; verified for the study data).
#' Otherwise controls would enter the median and be re-labelled as patient
#' subgroups.
#' @param d Analysis table with column 'group'.
#' @param vars Variables to check.
stop_if_controls_have_values <- function(d, vars) {
  for (v in intersect(vars, names(d))) {
    n_hc <- sum(d$group == "HC" & !is.na(d[[v]]), na.rm = TRUE)
    if (n_hc > 0) {
      stop(sprintf("%d control subjects have a non-missing value of '%s'; the median split ", n_hc, v),
           "assumes that only patients have values of this variable.")
    }
  }
}

#' Values of a variable for patients only (NA for everybody else)
#' @param x Numeric vector.
#' @param group Group vector ("SZ" = patients).
#' @return Numeric vector.
patients_only <- function(x, group) {
  out <- rep(NA, times = length(x))
  out[group == "SZ"] <- x[group == "SZ"]
  out
}

#' Three-group variable: controls vs. patients below / above the median
#'
#' Controls (group "HC") are labelled "CTR". Every row with a split value above
#' the median of all non-missing split values is labelled `high`, every row
#' with a value at or below the median `low` (in this order, as in the
#' analyses of the paper).
#' @param group Group vector ("HC" = controls).
#' @param split_value Numeric split variable.
#' @param low,high Labels for the two patient subgroups.
#' @param levels Factor level order (first level = reference group).
#' @param labels Displayed factor labels (same order as levels).
#' @return Factor.
median_split_groups <- function(group, split_value, low, high, levels, labels = levels) {
  out <- rep(NA_character_, length(group))
  out[group == "HC"] <- "CTR"
  med <- quantile(split_value, probs = 0.5, na.rm = TRUE)
  out[split_value > med] <- high
  out[split_value <= med] <- low
  factor(as.factor(out), levels = levels, labels = labels)
}

#' Antipsychotic medication subgroups (Figure 1D/G)
#' @param d Table with group and haloperidol_dose (haloperidol-equivalent dose).
#' @return Factor with levels CTR, "SCZ\nAP+" (dose > 0), "SCZ\nAP-" (dose == 0).
medication_groups <- function(d) {
  out <- rep(NA, times = nrow(d))
  out[d$group == "HC"] <- "CTR"
  out[d$group == "SZ" & d$haloperidol_dose > 0] <- "SCZ medicated"
  out[d$group == "SZ" & d$haloperidol_dose == 0] <- "SCZ non-medicated"
  factor(as.factor(out),
         levels = c("CTR", "SCZ medicated", "SCZ non-medicated"),
         labels = c("CTR", "SCZ\nAP+", "SCZ\nAP-"))
}

#' Add brain age model output, matched by subject ID
#' @param d Table with column 'subject'.
#' @param cfg Configuration list.
#' @return Rows of the brain age table re-ordered to match d (NA where not found).
read_brain_age_matched <- function(d, cfg) {
  bag <- readxl::read_excel(file.path(cfg$data_dir, cfg$files$brain_age))
  bag[match(d$subject, bag$subject), ]
}

#' Read the DNA methylation table (in-house cohort + external reference controls)
#' @param cfg Configuration list.
#' @return Tibble: rows of alldata_newDNAm.csv followed by rows of controls_DNAm.csv.
read_dnam_table <- function(cfg) {
  patients <- readr::read_csv(file.path(cfg$data_dir, cfg$files$dnam_patients),
                              show_col_types = FALSE)
  controls <- readr::read_csv(file.path(cfg$data_dir, cfg$files$dnam_controls),
                              show_col_types = FALSE)
  rbind(patients, controls)
}

#' Drop duplicated column names, keeping the LAST occurrence
#'
#' Needed after cbind() of tables that share column names.
#' @param d data.frame.
#' @return d without earlier duplicates.
drop_duplicated_columns <- function(d) {
  d[, !duplicated(colnames(d), fromLast = TRUE)]
}
