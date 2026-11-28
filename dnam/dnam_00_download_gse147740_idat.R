# -----------------------------------------------------------------------------
# dnam/dnam_00_download_gse147740_idat.R
# Purpose : Download the raw IDAT files of the external reference controls
#           (GEO GSE147740) for dnam_01b_harmonised_pc_clocks.R. Only samples with
#           a valid age are downloaded (the selection of dnam_01b). Files are fetched
#           one by one from the GEO sample folders with several parallel connections
#           (faster than the single 16.5 GB GSE147740_RAW.tar). Complete files are
#           skipped, so the script can simply be run again after an interruption.
#           Completeness is checked against the file sizes in GEO's filelist.txt.
# Output  : <geo_idat_dir>/GSM*_<Sentrix_ID>_<Sentrix_Position>_{Grn,Red}.idat.gz
# Usage   : Rscript dnam/dnam_00_download_gse147740_idat.R <geo_idat_dir> [n_parallel = 8]
# Requires: GEOquery; curl >= 7.66 on the PATH (Windows 10/11: curl.exe is built in)
# -----------------------------------------------------------------------------

suppressPackageStartupMessages(library(GEOquery))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript dnam_00_download_gse147740_idat.R <geo_idat_dir> [n_parallel]")
out_dir <- args[1]
n_parallel <- if (length(args) >= 2) as.integer(args[2]) else 8L
max_rounds <- 20L
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
curl_bin <- if (.Platform$OS.type == "windows") "curl.exe" else "curl"

# ---- 1. Samples with a valid age (as in dnam_01b) ---------------------------------
# The series matrix is fetched with curl (HTTP/1.1) rather than getGEO("GSE147740"),
# whose file listing on www.ncbi.nlm.nih.gov can fail with HTTP/2 stream errors.
matrix_file <- file.path(tempdir(), "GSE147740_series_matrix.txt.gz")
system2(curl_bin, c("-L", "-s", "-S", "--http1.1", "--retry", "5", "-o", shQuote(matrix_file),
                    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147740/matrix/GSE147740_series_matrix.txt.gz"))
pheno <- pData(getGEO(filename = matrix_file))
age <- suppressWarnings(as.numeric(pheno$`age:ch1`))
gsm_keep <- pheno$geo_accession[!is.na(age)]

# ---- 2. IDAT file names and sizes from GEO's file list -----------------------------
fl <- read.delim("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147740/suppl/filelist.txt",
                 stringsAsFactors = FALSE)
fl <- fl[fl$Type == "IDAT", c("Name", "Size")]
fl$gsm <- sub("_.*", "", fl$Name)
fl <- fl[fl$gsm %in% gsm_keep, ]
fl$url <- sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/%snnn/%s/suppl/%s",
                  substr(fl$gsm, 1, 7), fl$gsm, fl$Name)
fl$path <- file.path(out_dir, fl$Name)
message(length(gsm_keep), " samples with age; ", nrow(fl), " IDAT files, ",
        round(sum(as.numeric(fl$Size)) / 1e9, 2), " GB")

complete <- function() file.exists(fl$path) & file.size(fl$path) == fl$Size

# ---- 3. Download in rounds until all files are complete ---------------------------
for (round in seq_len(max_rounds)) {
  todo <- fl[!complete(), ]
  if (!nrow(todo)) break
  message(sprintf("Round %d: %d files to download (%.2f GB)", round, nrow(todo),
                  sum(as.numeric(todo$Size)) / 1e9))
  unlink(todo$path[file.exists(todo$path)])                   # drop partial files
  cfg <- tempfile(fileext = ".txt")
  writeLines(c(rbind(sprintf('url = "%s"', todo$url),
                     sprintf('output = "%s"', normalizePath(todo$path, winslash = "/", mustWork = FALSE)))),
             cfg)
  system2(curl_bin, c("--parallel", "--parallel-max", n_parallel, "-L", "-s", "-S",
                      "--retry", "5", "--retry-delay", "10", "--retry-all-errors", "-K", shQuote(cfg)))
  if (any(!complete())) Sys.sleep(30)
}

ok <- complete()
message(sprintf("Complete: %d of %d files (%.2f GB)", sum(ok), length(ok),
                sum(as.numeric(fl$Size[ok])) / 1e9))
if (!all(ok)) stop(sum(!ok), " files incomplete - run the script again to resume.")
message("All IDAT files complete: ", out_dir)
