# -----------------------------------------------------------------------------
# dnam/dnam_02_reference_controls.R
# Purpose : PCGrimAge of the external healthy reference controls
#           (GEO GSE147740, Illumina EPIC, quantile-normalised beta values;
#           Section 4.10). The full ENmix::methscore pipeline is not feasible
#           for this data set, so the PC-clock part of methscore is reproduced:
#           reduce to the clock CpGs, k-nearest-neighbour imputation of missing
#           betas, ENmix::rcp2 normalisation against the PC-clock reference
#           means, reference means for absent CpGs, ENmix:::calcPCClocks().
# Input   : <geo_dir>/GSE147740_beta_QN_normalisation.txt (unzipped GEO supplementary file)
#           phenotypes of GSE147740 (downloaded with GEOquery)
# Output  : <out_dir>/GSE147740_clock_betas.txt     (beta matrix reduced to clock CpGs)
#           <out_dir>/PCclock_CpGs.txt, PACE_CpGs.txt, PCGrim_PCPheno_PACE_union_CpGs.txt
#           <out_dir>/pheno_gse_corrected.csv       (SampleID, Age, Female)
#           <out_dir>/controls_pc_scores.csv        (SampleID, PCGrimAge)
# Usage   : Rscript dnam/dnam_02_reference_controls.R <geo_dir> <out_dir>
# Requires: ENmix, GEOquery, data.table, impute
# Note    : Reconstructed from interactive analysis code - see README / review
#           report. The equivalence check compares controls_pc_scores.csv with
#           the file used for the preprint.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ENmix)
  library(GEOquery)
  library(data.table)
  library(impute)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript dnam_02_reference_controls.R <geo_dir> <out_dir>")
geo_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
big_file <- file.path(geo_dir, "GSE147740_beta_QN_normalisation.txt")
small_file <- file.path(out_dir, "GSE147740_clock_betas.txt")

#' Load the PC-clock and DunedinPACE models shipped with ENmix (as methscore does)
#' @return list(pcc = PC-clock model list, pace_cpgs = DunedinPACE CpGs)
load_enmix_clock_models <- function() {
  env <- new.env()
  for (f in c("mage_ref.RData", "mPOA_Models.RData", "pcclock_model1.RData",
              "pcclock_model2.RData", "pcclock_model3.RData", "pcclock_model4.RData")) {
    load(system.file(f, package = "ENmix"), envir = env)
  }
  list(pcc = c(env$pcc1, env$pcc2, env$pcc3, env$pcc4),
       pace_cpgs = as.vector(env$mPOA_Models$model_probes))
}

# ---- 1. CpGs needed by the clocks ------------------------------------------------------
models <- load_enmix_clock_models()
pcclock_cpgs <- names(models$pcc$pcCpGs)
clock_cpgs_union <- unique(c(pcclock_cpgs, models$pace_cpgs))
write.table(pcclock_cpgs, file.path(out_dir, "PCclock_CpGs.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(models$pace_cpgs, file.path(out_dir, "PACE_CpGs.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(clock_cpgs_union, file.path(out_dir, "PCGrim_PCPheno_PACE_union_CpGs.txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)

# ---- 2. Reduce the GEO beta file to the clock CpGs (streamed in chunks) ----------------
chunk_size <- 100000
con_in <- file(big_file, open = "r")
con_out <- file(small_file, open = "w")
writeLines(readLines(con_in, n = 1), con_out)               # header
repeat {
  lines <- readLines(con_in, n = chunk_size)
  if (!length(lines)) break
  first_col <- gsub('^"|"$', "", sub("[[:space:]].*$", "", lines, useBytes = TRUE), useBytes = TRUE)
  keep <- first_col %in% clock_cpgs_union
  if (any(keep)) writeLines(lines[keep], con_out)
}
close(con_in)
close(con_out)

# ---- 3. Beta matrix of the reduced file ---------------------------------------------------
hdr <- readLines(small_file, n = 1)
sample_ids <- strsplit(hdr, "[[:space:]]+")[[1]]
sample_ids <- gsub("\\\\", "", sample_ids)
sample_ids <- gsub('^"|"$', "", sample_ids)
dat <- fread(small_file, skip = 1, header = FALSE, data.table = FALSE)
cpg_ids_gse <- gsub('^"|"$', "", dat[[1]], useBytes = TRUE)
betas_gse <- as.matrix(dat[, -1, drop = FALSE])
rownames(betas_gse) <- cpg_ids_gse
colnames(betas_gse) <- sample_ids

# ---- 4. Phenotypes (age, sex) --------------------------------------------------------------
gse <- getGEO("GSE147740", GSEMatrix = TRUE)
pheno_full <- pData(gse[[1]])
pheno_gse <- data.frame(
  SampleID = sub("^\\S+\\s+", "", pheno_full$title),      # e.g. "200551600067_R01C01"
  Age = as.numeric(pheno_full$`age:ch1`),
  Female = ifelse(pheno_full$`Sex:ch1` == "F", 1, 0),
  row.names = pheno_full$title)
common_ids <- intersect(colnames(betas_gse), pheno_gse$SampleID)
betas_gse <- betas_gse[, common_ids, drop = FALSE]
pheno_gse <- pheno_gse[common_ids, , drop = FALSE]

age_missing <- is.na(pheno_gse$Age)
pheno_gse_corrected <- pheno_gse[!age_missing, ]
betas_gse_corrected <- betas_gse[, !age_missing]
write.csv(pheno_gse_corrected, file.path(out_dir, "pheno_gse_corrected.csv"))

# ---- 5. kNN imputation of missing betas --------------------------------------------------
print(summary(colMeans(is.na(betas_gse_corrected))))       # fraction missing per sample
betas_gse_imp <- as.matrix(impute.knn(betas_gse_corrected, colmax = 1)$data)

# ---- 6. PC clocks ---------------------------------------------------------------------------

#' PC-clock part of ENmix::methscore
#' @param datMeth Beta matrix (CpGs x samples, rownames = CpG IDs).
#' @param datPheno data.frame with SampleID, Age, Female.
#' @param normalize Apply ENmix::rcp2 normalisation against the clock reference means.
#' @param fastImputation Replace remaining NAs by the CpG mean.
#' @return data.frame with SampleID, PCGrimAge (the only clock analysed in the paper).
methscore_pc_only <- function(datMeth, datPheno, normalize = FALSE, fastImputation = TRUE) {
  stopifnot(all(c("Age", "Female", "SampleID") %in% colnames(datPheno)))
  common_ids <- intersect(colnames(datMeth), datPheno$SampleID)
  if (length(common_ids) == 0) stop("No overlapping SampleID between datMeth and datPheno")
  datMeth <- as.matrix(datMeth[, common_ids, drop = FALSE])
  datPheno <- datPheno[match(common_ids, datPheno$SampleID), , drop = FALSE]
  if (sum(is.na(datPheno)) > 0) stop("Missing values in datPheno are not allowed")
  if (min(datMeth, na.rm = TRUE) < 0 || max(datMeth, na.rm = TRUE) > 1) stop("datMeth values should be within [0,1]")

  if (fastImputation) {
    for (i in seq_len(nrow(datMeth))) {
      idx <- is.na(datMeth[i, ])
      if (any(idx)) datMeth[i, idx] <- mean(datMeth[i, ], na.rm = TRUE)
    }
  }
  pcc <- load_enmix_clock_models()$pcc
  modelcg <- names(pcc$pcCpGs)
  datMeth <- datMeth[rownames(datMeth) %in% modelcg, , drop = FALSE]
  missedcg <- modelcg[!(modelcg %in% rownames(datMeth))]
  refdat <- data.frame(cg = names(pcc$pcCpGs), meth_mean = pcc$pcCpGs, stringsAsFactors = FALSE)
  if (normalize) datMeth <- ENmix::rcp2(datMeth, refdat)
  if (length(missedcg) > 0) {
    refdat_sub <- refdat[refdat$cg %in% missedcg, , drop = FALSE]
    missed <- matrix(rep(refdat_sub$meth_mean, ncol(datMeth)), nrow = nrow(refdat_sub),
                     dimnames = list(refdat_sub$cg, colnames(datMeth)))
    datMeth <- rbind(datMeth, missed)
  }
  pc_res <- ENmix:::calcPCClocks(methdat = datMeth, phenodat = datPheno, pcc = pcc)
  pc_res[, c("SampleID", "PCGrimAge"), drop = FALSE]
}

pheno_min <- data.frame(SampleID = pheno_gse_corrected$SampleID, Age = pheno_gse_corrected$Age,
                        Female = pheno_gse_corrected$Female, stringsAsFactors = FALSE)
# RECONSTRUCTED (see review report): the interactive original took the CpG IDs
# from the first column of a re-imported copy of the imputed matrix; here the
# CpG IDs are the row names of the imputed matrix.
pc_scores <- methscore_pc_only(betas_gse_imp, pheno_min, normalize = TRUE, fastImputation = TRUE)
write.csv(pc_scores, file.path(out_dir, "controls_pc_scores.csv"))
message("Written: ", file.path(out_dir, "controls_pc_scores.csv"))
