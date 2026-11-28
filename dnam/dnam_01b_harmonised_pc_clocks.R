# -----------------------------------------------------------------------------
# dnam/dnam_01b_harmonised_pc_clocks.R
# Purpose : PC clock PCGrimAge of the patients AND of the external
#           reference controls (GEO GSE147740) with one identical pipeline from
#           raw IDAT files (Section 4.10). Replaces dnam_01 + dnam_02 for the main
#           analysis: previously the controls started from the GEO quantile-
#           normalised betas without probe filtering, the patients from IDATs.
#           Steps, identical for both groups:
#             - sample QC: excluded if > 1% of probes have detection p >= 0.01
#             - Noob normalisation (minfi, single-sample)
#             - probe filtering: detected (p < 0.01) in ALL retained samples of
#               BOTH groups, no SNP at the CpG / single-base extension (MAF 1%),
#               not cross-reactive -> one common CpG set for patients and controls
#             - PC clocks as in ENmix::methscore(normalize = TRUE): rcp2
#               normalisation against the PC-clock reference means, reference means
#               for absent clock CpGs, ENmix:::calcPCClocks()
#           Noob and rcp2 work per sample, so processing in batches gives the same
#           result as one joint run; only the PC-clock CpGs are kept after Noob
#           (methscore uses no other CpGs for the PC clocks).
# Input   : <patient_idat_dir>/<Sentrix_ID>/<Sentrix_ID>_<Sentrix_Position>_{Grn,Red}.idat[.gz]
#           <patient_sample_sheet>: CSV with Sample_ID, Sentrix_ID, Sentrix_Position,
#                                   Gender (M/F), Age (years)   (as for dnam_01)
#           <geo_idat_dir>/GSM*_<Sentrix_ID>_<Sentrix_Position>_{Grn,Red}.idat.gz
#                                   (unpacked GSE147740_RAW.tar)
#           phenotypes of GSE147740 (series matrix; downloaded once to
#           <parent of geo_idat_dir>/GSE147740_series_matrix.txt.gz)
# Output  : <out_dir>/results_pat.csv          (SampleID, Age.x, Female, PCGrimAge)
#           <out_dir>/controls_pc_scores.csv   (SampleID, PCGrimAge)
#           <out_dir>/pheno_gse_corrected.csv  (SampleID, Age, Female)
#           -> same file formats as dnam_01/dnam_02, input for dnam_03
#           <out_dir>/harmonised_qc_summary.txt (sample and CpG counts, sex check)
# Usage   : Rscript dnam/dnam_01b_harmonised_pc_clocks.R <patient_idat_dir>
#             <patient_sample_sheet.csv> <geo_idat_dir> <out_dir> [batch_size = 100]
# Requires: minfi, ENmix, GEOquery, IlluminaHumanMethylationEPICmanifest,
#           IlluminaHumanMethylationEPICanno.ilm10b4.hg19, readr,
#           maxprobes (GitHub: markgene/maxprobes; cross-reactive EPIC probes)
# Note    : Not runnable without the (non-public) patient IDAT files. GSE147740_RAW.tar
#           is about 16.5 GB.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(minfi)
  library(ENmix)
  library(GEOquery)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript dnam_01b_harmonised_pc_clocks.R <patient_idat_dir> <patient_sample_sheet.csv> ",
       "<geo_idat_dir> <out_dir> [batch_size]")
}
patient_idat_dir <- args[1]
patient_sample_sheet <- args[2]
geo_idat_dir <- args[3]
out_dir <- args[4]
batch_size <- if (length(args) >= 5) as.integer(args[5]) else 100L
if (!requireNamespace("maxprobes", quietly = TRUE)) {
  stop("Package 'maxprobes' is required: remotes::install_github('markgene/maxprobes')")
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# QC thresholds (as in dnam_01)
detection_p_cutoff <- 0.01        # probe detected if detection p < 0.01
max_failed_probe_fraction <- 0.01 # sample excluded if > 1% of probes not detected

# PC-clock models, loaded as in ENmix::methscore
clock_env <- new.env()
for (f in c("pcclock_model1.RData", "pcclock_model2.RData", "pcclock_model3.RData",
            "pcclock_model4.RData")) {
  load(system.file(f, package = "ENmix"), envir = clock_env)
}
pcc <- c(clock_env$pcc1, clock_env$pcc2, clock_env$pcc3, clock_env$pcc4)
pc_cpgs <- names(pcc$pcCpGs)

# ---- 1. Sample lists ---------------------------------------------------------------------
# Patients (as in dnam_01)
targets_pat <- read_csv(patient_sample_sheet, show_col_types = FALSE)
targets_pat$Sentrix_ID <- trimws(targets_pat$Sentrix_ID)
targets_pat$Sentrix_Position <- trimws(targets_pat$Sentrix_Position)
targets_pat <- data.frame(
  SampleID = targets_pat$Sample_ID,
  Age = as.numeric(targets_pat$Age),
  Female = ifelse(toupper(targets_pat$Gender) == "F", 1L, 0L),
  Basename = file.path(patient_idat_dir, targets_pat$Sentrix_ID,
                       paste0(targets_pat$Sentrix_ID, "_", targets_pat$Sentrix_Position)),
  stringsAsFactors = FALSE)

# Controls: GSE147740 samples with a valid age (selection as in dnam_02)
# The series matrix is fetched with curl (HTTP/1.1) rather than getGEO("GSE147740"),
# whose file listing on www.ncbi.nlm.nih.gov can fail with HTTP/2 stream errors.
# It is kept next to the GEO IDAT folder and only downloaded again if it is missing
# or incomplete. R reads truncated gzip files silently up to the break, so
# completeness is checked against the gzip trailer (last 4 bytes = uncompressed
# size mod 2^32).
matrix_file <- file.path(dirname(normalizePath(geo_idat_dir)), "GSE147740_series_matrix.txt.gz")
gzip_complete <- function(path) {
  if (!file.exists(path) || file.size(path) < 18) return(FALSE)
  tryCatch({
    con <- file(path, "rb")
    seek(con, file.size(path) - 4)
    trailer_size <- readBin(con, "integer", size = 4, endian = "little")
    close(con)
    con <- gzfile(path, "rb")
    on.exit(close(con))
    n <- 0
    repeat {
      chunk <- readBin(con, "raw", 1e7)
      if (length(chunk) == 0) break
      n <- n + length(chunk)
    }
    (n %% 2^32) == (trailer_size %% 2^32)
  }, error = function(e) FALSE, warning = function(w) FALSE)
}
for (attempt in 1:5) {
  if (gzip_complete(matrix_file)) break
  message("Downloading the GSE147740 series matrix (attempt ", attempt, ") ...")
  system2(if (.Platform$OS.type == "windows") "curl.exe" else "curl",
          c("-L", "-s", "-S", "--http1.1", "--retry", "5", "--retry-all-errors", "-o",
            shQuote(matrix_file),
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147740/matrix/GSE147740_series_matrix.txt.gz"))
}
if (!gzip_complete(matrix_file)) {
  stop("GSE147740 series matrix could not be downloaded completely: ", matrix_file)
}
pheno_full <- pData(getGEO(filename = matrix_file))
targets_ctrl <- data.frame(
  SampleID = sub("^\\S+\\s+", "", pheno_full$title),      # e.g. "200551600067_R01C01"
  Age = as.numeric(pheno_full$`age:ch1`),
  Female = ifelse(pheno_full$`Sex:ch1` == "F", 1L, 0L),
  stringsAsFactors = FALSE)
targets_ctrl$Basename <- file.path(geo_idat_dir,
                                   paste0(pheno_full$geo_accession, "_", targets_ctrl$SampleID))
n_ctrl_geo <- nrow(targets_ctrl)
targets_ctrl <- targets_ctrl[!is.na(targets_ctrl$Age), ]
n_ctrl_age <- nrow(targets_ctrl)
idat_present <- file.exists(paste0(targets_ctrl$Basename, "_Grn.idat.gz")) |
  file.exists(paste0(targets_ctrl$Basename, "_Grn.idat"))
targets_ctrl <- targets_ctrl[idat_present, ]
message("Controls: ", n_ctrl_geo, " in GEO, ", n_ctrl_age, " with age, ",
        nrow(targets_ctrl), " with IDAT files")

# ---- 2. Per batch: sample QC, Noob, detection and SNP/cross-reactive flags -----------------
#' Process one batch of samples
#' @param targets data.frame with SampleID, Female, Basename.
#' @return list(betas = Noob betas of the PC-clock CpGs for samples passing QC,
#'   detected = CpGs detected in all retained samples, snp_ok = CpGs passing the SNP and
#'   cross-reactive filters, failed = excluded SampleIDs, sex = predicted vs. reported sex)
process_batch <- function(targets) {
  rgSet <- read.metharray(targets$Basename, force = TRUE)
  colnames(rgSet) <- targets$SampleID
  detP <- detectionP(rgSet)
  failed <- colMeans(detP > detection_p_cutoff) > max_failed_probe_fraction
  rgSet <- rgSet[, !failed]
  detP <- detP[, !failed, drop = FALSE]
  targets <- targets[!failed, ]

  # Sex check (reported only); getSex() clusters the samples and fails for very small batches
  sex_predicted <- tryCatch(getSex(mapToGenome(preprocessRaw(rgSet)), cutoff = -2)$predictedSex,
                            error = function(e) rep(NA_character_, ncol(rgSet)))
  sex <- data.frame(predicted = sex_predicted, reported = ifelse(targets$Female == 1, "F", "M"))

  mSetNorm <- preprocessNoob(rgSet, dyeMethod = "single")
  detected <- rownames(detP)[rowMeans(detP < detection_p_cutoff) == 1]
  gmSet <- mapToGenome(mSetNorm)
  snp_ok <- rownames(maxprobes::dropXreactiveLoci(dropLociWithSnps(gmSet, snpAnno = NULL, maf = 0.01,
                                                                   snps = c("SBE", "CpG"))))
  betas <- getBeta(gmSet)
  betas <- betas[rownames(betas) %in% pc_cpgs, , drop = FALSE]
  list(betas = betas, detected = intersect(detected, pc_cpgs), snp_ok = intersect(snp_ok, pc_cpgs),
       failed = names(failed)[failed], sex = sex)
}

#' Process all samples of one group in batches
process_group <- function(targets, label) {
  batches <- split(seq_len(nrow(targets)), ceiling(seq_len(nrow(targets)) / batch_size))
  n_b <- length(batches)
  if (n_b > 1 && length(batches[[n_b]]) < batch_size / 2) {   # small remainder joins the previous batch
    batches[[n_b - 1]] <- c(batches[[n_b - 1]], batches[[n_b]])
    batches[[n_b]] <- NULL
  }
  res <- lapply(seq_along(batches), function(b) {
    message(label, ": batch ", b, " of ", length(batches))
    process_batch(targets[batches[[b]], ])
  })
  common_rows <- Reduce(intersect, lapply(res, function(r) rownames(r$betas)))
  list(betas = do.call(cbind, lapply(res, function(r) r$betas[common_rows, , drop = FALSE])),
       detected = Reduce(intersect, lapply(res, `[[`, "detected")),
       snp_ok = Reduce(intersect, lapply(res, `[[`, "snp_ok")),
       failed = unlist(lapply(res, `[[`, "failed")),
       sex = do.call(rbind, lapply(res, `[[`, "sex")))
}

pat <- process_group(targets_pat, "Patients")
ctrl <- process_group(targets_ctrl, "Controls")

# ---- 3. Common CpG set ----------------------------------------------------------------------
keep <- Reduce(intersect, list(rownames(pat$betas), rownames(ctrl$betas),
                               pat$detected, ctrl$detected, pat$snp_ok, ctrl$snp_ok))
betas_pat <- pat$betas[keep, , drop = FALSE]
betas_ctrl <- ctrl$betas[keep, , drop = FALSE]
stopifnot(!anyNA(betas_pat), !anyNA(betas_ctrl))

# ---- 4. PC clocks (PC-clock part of ENmix::methscore, normalize = TRUE) ---------------------
#' rcp2 against the PC-clock reference means, reference means for absent clock CpGs,
#' then ENmix:::calcPCClocks(); identical for patients and controls.
#' @param betas Beta matrix (PC-clock CpGs x samples).
#' @param pheno data.frame with SampleID, Age, Female (rows in the column order of betas).
#' @return data.frame with SampleID, PCGrimAge (the only clock analysed in the paper).
pc_clocks <- function(betas, pheno) {
  refdat <- data.frame(cg = names(pcc$pcCpGs), meth_mean = pcc$pcCpGs, stringsAsFactors = FALSE)
  betas <- ENmix::rcp2(betas, refdat)
  missedcg <- setdiff(pc_cpgs, rownames(betas))
  if (length(missedcg) > 0) {
    refsub <- refdat[refdat$cg %in% missedcg, , drop = FALSE]
    betas <- rbind(betas, matrix(rep(refsub$meth_mean, ncol(betas)), nrow = nrow(refsub),
                                 dimnames = list(refsub$cg, colnames(betas))))
  }
  res <- ENmix:::calcPCClocks(methdat = betas, phenodat = pheno, pcc = pcc)
  res[, c("SampleID", "PCGrimAge")]
}

pheno_pat <- targets_pat[match(colnames(betas_pat), targets_pat$SampleID), c("SampleID", "Age", "Female")]
pheno_ctrl <- targets_ctrl[match(colnames(betas_ctrl), targets_ctrl$SampleID), c("SampleID", "Age", "Female")]
scores_pat <- pc_clocks(betas_pat, pheno_pat)
scores_ctrl <- pc_clocks(betas_ctrl, pheno_ctrl)

# ---- 5. Output in the formats of dnam_01 / dnam_02 (input for dnam_03) ----------------------
results_pat <- merge(data.frame(SampleID = pheno_pat$SampleID, Age.x = pheno_pat$Age,
                                Female = pheno_pat$Female),
                     scores_pat, by = "SampleID", sort = FALSE)
write.csv(results_pat, file.path(out_dir, "results_pat.csv"))
write.csv(scores_ctrl, file.path(out_dir, "controls_pc_scores.csv"))
write.csv(pheno_ctrl, file.path(out_dir, "pheno_gse_corrected.csv"), row.names = FALSE)

sink(file.path(out_dir, "harmonised_qc_summary.txt"))
cat("Harmonised PC-clock processing (dnam_01b), ", format(Sys.time()), "\n\n", sep = "")
cat("Patients: ", nrow(targets_pat), " in sample sheet, ", length(pat$failed),
    " failed sample QC, ", ncol(betas_pat), " analysed\n", sep = "")
cat("Controls: ", n_ctrl_geo, " in GEO, ", n_ctrl_age, " with age, ", nrow(targets_ctrl),
    " with IDAT files, ", length(ctrl$failed), " failed sample QC, ", ncol(betas_ctrl),
    " analysed\n\n", sep = "")
cat("PC-clock CpGs: ", length(pc_cpgs), " in the model\n", sep = "")
cat("  on the array (both groups):       ", length(intersect(rownames(pat$betas), rownames(ctrl$betas))), "\n")
cat("  removed, not detected (patients): ", length(setdiff(rownames(pat$betas), pat$detected)), "\n")
cat("  removed, not detected (controls): ", length(setdiff(rownames(ctrl$betas), ctrl$detected)), "\n")
cat("  removed, SNP or cross-reactive:   ", length(setdiff(rownames(pat$betas), pat$snp_ok)), "\n")
cat("  used (common set):                ", length(keep), "\n")
cat("  replaced by reference means:      ", length(pc_cpgs) - length(keep), "\n\n")
cat("Sex check, patients (predicted x reported):\n")
print(table(pat$sex, useNA = "ifany"))
cat("\nSex check, controls (predicted x reported):\n")
print(table(ctrl$sex, useNA = "ifany"))
cat("\nMean PCGrimAge - age: patients ", round(mean(scores_pat$PCGrimAge - pheno_pat$Age), 2),
    ", controls ", round(mean(scores_ctrl$PCGrimAge - pheno_ctrl$Age), 2), "\n", sep = "")
sink()
message("Written: ", out_dir)
