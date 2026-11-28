# -----------------------------------------------------------------------------
# dnam/dnam_01_patient_clocks.R
# Purpose : Epigenetic clocks of the patients from Illumina EPIC IDAT files
#           (Section 4.10): sample QC (detection p), Noob normalisation,
#           probe filtering (detection, SNP, cross-reactive), blood cell-type
#           deconvolution (IDOL), and PC clocks (PCGrimAge, PCPhenoAge, ...)
#           with ENmix::methscore (reference-based normalisation, imputation).
# Input   : <idat_dir>/<Sentrix_ID>/<Sentrix_ID>_<Sentrix_Position>_{Grn,Red}.idat
#           <sample_sheet>: CSV with Sample_ID, Sentrix_ID, Sentrix_Position,
#                           Gender (M/F), Age (years)
# Output  : <out_dir>/results_pat.csv  (one row per array sample; used by dnam_03)
# Usage   : Rscript dnam/dnam_01_patient_clocks.R <idat_dir> <sample_sheet.csv> <out_dir>
# Requires: minfi, ENmix, FlowSorted.Blood.EPIC,
#           IlluminaHumanMethylationEPICmanifest,
#           IlluminaHumanMethylationEPICanno.ilm10b4.hg19, readr, dplyr,
#           maxprobes (GitHub: markgene/maxprobes; dropXreactiveLoci)
# Note    : Not runnable without the (non-public) IDAT files.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(minfi)
  library(ENmix)
  library(FlowSorted.Blood.EPIC)
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript dnam_01_patient_clocks.R <idat_dir> <sample_sheet.csv> <out_dir>")
idat_dir <- args[1]
sample_sheet <- args[2]
out_dir <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# QC thresholds
detection_p_cutoff <- 0.01        # probe detected if detection p < 0.01
max_failed_probe_fraction <- 0.01 # sample excluded if > 1% of probes not detected

# ---- 1. Load IDATs -------------------------------------------------------------
targets <- read_csv(sample_sheet, show_col_types = FALSE)
targets$Sentrix_ID <- trimws(targets$Sentrix_ID)
targets$Sentrix_Position <- trimws(targets$Sentrix_Position)
targets$Basename <- file.path(idat_dir, targets$Sentrix_ID,
                              paste0(targets$Sentrix_ID, "_", targets$Sentrix_Position))
rgSet <- read.metharray.exp(targets = targets, force = TRUE)
message("Loaded ", ncol(rgSet), " samples")

# ---- 2. Sample QC ----------------------------------------------------------------
detP <- detectionP(rgSet)
failed_samples <- colMeans(detP > detection_p_cutoff) > max_failed_probe_fraction
message("Samples failing QC: ", sum(failed_samples))
rgSet <- rgSet[, !failed_samples]
targets <- targets[!failed_samples, ]
detP <- detP[, !failed_samples]

# Sex check (printed only): predicted vs. reported sex
sex_predicted <- getSex(mapToGenome(preprocessRaw(rgSet)), cutoff = -2)
print(table(predicted = sex_predicted$predictedSex, reported = targets$Gender))

# ---- 3. Normalisation and probe filtering -------------------------------------------
mSetNorm <- preprocessNoob(rgSet, dyeMethod = "single")
mSetNorm <- mSetNorm[rowMeans(detP < detection_p_cutoff) == 1, ]
mSetNorm <- dropLociWithSnps(mapToGenome(mSetNorm), snpAnno = NULL, maf = 0.01, snps = c("SBE", "CpG"))
mSetNorm <- maxprobes::dropXreactiveLoci(mSetNorm)
betas <- getBeta(mSetNorm)
message("Final beta matrix: ", nrow(betas), " CpGs x ", ncol(betas), " samples")

# ---- 4. Cell-type deconvolution (IDOL EPIC reference) ---------------------------------
cell_counts <- estimateCellCounts2(
  rgSet, compositeCellType = "Blood", processMethod = "preprocessNoob", probeSelect = "IDOL",
  cellTypes = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu"),
  referencePlatform = "IlluminaHumanMethylationEPIC", returnAll = FALSE)
cell_counts_df <- as.data.frame(cell_counts$prop)
cell_counts_df$Sample_Name <- rownames(cell_counts_df)

targets$Sentrix_Full <- paste0(targets$Sentrix_ID, "_", targets$Sentrix_Position)
colnames(betas) <- targets$Sample_ID[match(colnames(betas), targets$Sentrix_Full)]

# ---- 5. Epigenetic clocks (ENmix::methscore) -------------------------------------------
pheno <- data.frame(
  SampleID = targets$Sample_ID,
  Age = as.numeric(targets$Age),
  Female = ifelse(toupper(targets$Gender) == "F", 1L, 0L)
)
stopifnot(all(colnames(betas) == pheno$SampleID))
betas <- betas[, pheno$SampleID]

scores <- methscore(datMeth = betas, datPheno = pheno, fastImputation = TRUE, normalize = TRUE)
scores$Sample_Name <- rownames(scores)

results <- left_join(pheno, scores, by = c("SampleID" = "SampleID"))
cell_counts_df$SampleID <- targets$Sample_ID[match(cell_counts_df$Sample_Name, targets$Sentrix_Full)]
results <- left_join(results, cell_counts_df, by = "SampleID")
write.csv(results, file.path(out_dir, "results_pat.csv"))
message("Written: ", file.path(out_dir, "results_pat.csv"))
