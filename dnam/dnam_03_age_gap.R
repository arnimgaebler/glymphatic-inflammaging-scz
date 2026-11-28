# -----------------------------------------------------------------------------
# dnam/dnam_03_age_gap.R
# Purpose : Age-calibrated DNAm age gaps (Section 4.10).
#           Expected PCGrimAge given age is modelled by linear
#           regression in the external controls:
#             - controls: 5-fold cross-fitting (out-of-fold predictions; seed 123)
#             - patients: model fitted on all controls
#           AgeGap = observed - expected.
# Input   : <in_dir>/results_pat.csv          (dnam_01)
#           <in_dir>/controls_pc_scores.csv   (dnam_02)
#           <in_dir>/pheno_gse_corrected.csv  (dnam_02)
# Output  : <out_dir>/combined_age_gaps.csv  (patients and controls; columns
#           SampleID, Age, Female, group, PCGrimAge, PCGrimAge_pred, AgeGap_PCGrimAge).
#           PCPhenoAge is not analysed in the paper and is not computed here.
# Usage   : Rscript dnam/dnam_03_age_gap.R <in_dir> <out_dir>
# Requires: readr, dplyr
# Note    : The AgeGap_PCGrimAge values were subsequently added to the in vivo
#           table (alldata_newDNAm.csv / controls_DNAm.csv) used in scripts/08;
#           that merge step is not part of the original code base.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
in_dir <- if (length(args) >= 1) args[1] else "data"
out_dir <- if (length(args) >= 2) args[2] else file.path("results", "dnam")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_folds <- 5L
cross_fitting_seed <- 123

results_pat <- read_csv(file.path(in_dir, "results_pat.csv"))
controls_pc_scores <- read_csv(file.path(in_dir, "controls_pc_scores.csv"))
controls_pc_scores <- controls_pc_scores[, -1]            # drop row-name column
pheno_gse_corrected <- read_csv(file.path(in_dir, "pheno_gse_corrected.csv"))
pheno_gse_corrected <- pheno_gse_corrected[, c("SampleID", "Age", "Female")]
results_ctrl <- left_join(pheno_gse_corrected, controls_pc_scores, by = "SampleID")

patients <- results_pat[, c("SampleID", "Age.x", "Female", "PCGrimAge")]
colnames(patients) <- c("SampleID", "Age", "Female", "PCGrimAge")
controls <- results_ctrl[, c("SampleID", "Age", "Female", "PCGrimAge")]
controls$group <- "control"
patients$group <- "patient"
controls <- controls[complete.cases(controls[, c("Age", "PCGrimAge")]), ]
patients <- patients[complete.cases(patients[, c("Age")]), ]

# ---- Controls: 5-fold cross-fitted expected clock values -----------------------------------
set.seed(cross_fitting_seed)
fold_ids <- sample(rep(1:n_folds, length.out = nrow(controls)))
pred_ctrl <- data.frame(SampleID = controls$SampleID, PCGrimAge_pred = NA_real_,
                        stringsAsFactors = FALSE)
for (k in seq_len(n_folds)) {
  train <- controls[fold_ids != k, ]
  test_idx <- which(fold_ids == k)
  pred_ctrl$PCGrimAge_pred[test_idx] <- predict(lm(PCGrimAge ~ Age, data = train),
                                                newdata = controls[test_idx, ])
}

# ---- Patients: expected clock values from a model on all controls ---------------------------
patients$PCGrimAge_pred_ctrlModel <- predict(lm(PCGrimAge ~ Age, data = controls), newdata = patients)

# ---- Age gaps -------------------------------------------------------------------------------------
ctrl_age_gaps <- merge(controls, pred_ctrl, by = "SampleID", all.x = TRUE)
ctrl_age_gaps$group <- "control"
ctrl_age_gaps$AgeGap_PCGrimAge <- ctrl_age_gaps$PCGrimAge - ctrl_age_gaps$PCGrimAge_pred

pat_age_gaps <- patients[, c("SampleID", "Age", "Female", "group", "PCGrimAge", "PCGrimAge_pred_ctrlModel")]
colnames(pat_age_gaps) <- c("SampleID", "Age", "Female", "group", "PCGrimAge", "PCGrimAge_pred")
pat_age_gaps$AgeGap_PCGrimAge <- pat_age_gaps$PCGrimAge - pat_age_gaps$PCGrimAge_pred

combined_age_gaps <- rbind(pat_age_gaps, ctrl_age_gaps)
print(summary(lm(AgeGap_PCGrimAge ~ group + Female, data = combined_age_gaps)))
write.csv(combined_age_gaps, file.path(out_dir, "combined_age_gaps.csv"), row.names = FALSE)
message("Written: ", file.path(out_dir, "combined_age_gaps.csv"))
