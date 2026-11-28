# -----------------------------------------------------------------------------
# run_analysis.R
# Purpose : Entry point for the statistical analyses of the in vivo cohort
#           (Figures 1-4 and 8C-D of the preprint). Runs scripts/01_* to 09_*
#           in order. Each script writes its figures to results/figures,
#           numerical results to results/tables and text reports to results/text.
# Usage   : Rscript run_analysis.R [--data <data_dir>] [--out <output_dir>] [--only 03,05] [--imaging <study table in data_dir>]
#                                  [--style preprint|brain]
#           (defaults: ./data, ./results, preprint figure labels; see config/config.R)
#           --style brain: figure labels in the style of the journal Brain (italic P,
#           "2.4 x 10^-4"); use a separate --out folder, tables/text are identical.
# Requires: R >= 4.2; packages listed in README.md
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)   # combines forest plot and p-value column (Figure 1C/F)
  library(lavaan)
})

# ---- Locate repository and parse arguments ------------------------------------
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
repo_root <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1])))
} else {
  getwd()
}
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) NULL else args[i + 1]
}

source(file.path(repo_root, "config", "config.R"))
if (!is.null(get_arg("--imaging"))) Sys.setenv(GLYMPH_IMAGING_FILE = get_arg("--imaging"))
cfg <- make_config(repo_root, data_dir = get_arg("--data"), output_dir = get_arg("--out"),
                   figure_style = get_arg("--style"))
options(glymph.figure_style = cfg$figure_style)   # read by the figure label helpers in R/plotting.R
for (f in list.files(file.path(repo_root, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)

steps <- c(
  "01_fig1cf_mixed_models.R",
  "02_fig1b_alps_cpv_correlation.R",
  "03_fig1dg_medication_subgroups.R",
  "04_fig2_inflammation_subgroups.R",
  "05_fig3_prs_subgroups.R",
  "06_fig4_structural_equation_models.R",
  "07_fig8c_brain_age.R",
  "08_fig8d_dnam_age.R",
  "09_fig2c_3b_continuous_models.R"
)
only <- get_arg("--only")
if (!is.null(only)) {
  wanted <- strsplit(only, ",")[[1]]
  steps <- steps[substr(steps, 1, 2) %in% wanted]
}

dir.create(cfg$output_dir, showWarnings = FALSE, recursive = TRUE)
message("Data   : ", normalizePath(cfg$data_dir, mustWork = FALSE))
message("Output : ", normalizePath(cfg$output_dir, mustWork = FALSE))
message("Figure labels: ", cfg$figure_style)
message("Study table: ", cfg$files$imaging)

for (step in steps) {
  message("\n==== ", step, " ====")
  source(file.path(repo_root, "scripts", step), local = new.env(), echo = FALSE)
}
message("\nDone. Results in ", normalizePath(cfg$output_dir))
