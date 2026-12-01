# Glymphatic dysfunction and "inflammaging" in schizophrenia – in vivo image processing and analysis code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24721013.svg)](https://doi.org/10.5281/zenodo.24721013)

Analysis code for the in vivo part of the study: DTI-ALPS index and choroid plexus volume (CPV) as MRI markers of glymphatic function in 115 patients with schizophrenia (SCZ) and 73 healthy controls (CTR), their relation to antipsychotic medication, peripheral inflammatory markers, pathway-specific polygenic risk scores (PRS), cognition (BACS; structural equation models), MRI brain age and DNA methylation (PCGrimAge) age.

This repository contains the analysis code for:

> Tan X, Simon M, Rosebrock D, Firuleva M, Gruber-Schoffnegger D, Fuerst M, Aldisi R, Heilmann-Heimbach S, Bechter K, Schnellbaecher G, Frodl T, Mathiak K, Gaebler AJ (2026). Multimodal evidence for impaired glymphatic brain clearance as a mediator of "inflammaging" in schizophrenia – integrating insights from in vivo neuroimaging, omics, and post-mortem single nucleus-RNA-Seq data. *bioRxiv* (preprint). https://doi.org/10.64898/2026.09.24.753662

**Scope.** Included: the image processing for DTI-ALPS, choroid plexus volume (CPV) and brain age (`python/`, Sections 4.4 and 4.9), the statistical analyses of the in vivo cohort (Figures 1–4, 8C–D), the pathway-specific PRS (Section 4.6), the DNA methylation age gaps (Section 4.10), and the post-mortem single-nucleus RNA-seq analyses (`postmortem/`, Section 4.8; Figures 5–7, 8B, Supplementary Figure 2, Supplementary Table 2; with their own README). Not included: CAT12 feature extraction and selection of the openBHB controls (brain-age input tables), and the step that merges the imaging, clinical, blood and genetic data into the subject-level table.

Code changes relative to the scripts that produced the preprint's numbers are listed in `CHANGES.md`.

## Pipeline

| Step | Script | Input (`data/`) | Output (`results/`) | Paper |
|---|---|---|---|---|
| PRS 1 | `prs/prs_01_filter_snps.m` | Supplementary Table 3 of Trubetskoy et al. (2022), `SNP_table_fix.csv`, `SNP_table_gt.csv` | genotyped index SNPs with < 10 % missing genotypes, samples with < 10 % missing genotypes, risk-allele dosages (CHANGES.md Nr. 10, 11) | 4.6 |
| PRS 2 | `prs/prs_02_split_loci_into_genes.m` | step 1 | one row per gene of each locus | 4.6 |
| PRS 3 | `prs/prs_03_go_mapping.R` | step 2 | GO terms per gene (biomaRt / Ensembl) | 4.6 |
| PRS 4 | `prs/prs_04_assign_loci_to_pathways.m` | steps 2–3 | loci per pathway (immune, senescence, reactive oxygen, genome maintenance, aging) | 4.6, Fig. 3A |
| PRS 5 | `prs/prs_05_compute_prs.m` | steps 1, 4 | `prs_matrix.csv` (PRS per pathway and sample) | 4.6 |
| DNAm 1 | `dnam/dnam_01b_harmonised_pc_clocks.R` | EPIC IDAT files + sample sheet (patients), GEO GSE147740 IDAT files (controls) | `results_pat.csv`, `controls_pc_scores.csv`, `pheno_gse_corrected.csv` (PC clocks, identical pipeline for both groups) | 4.10 |
| DNAm 3 | `dnam/dnam_03_age_gap.R` | DNAm 1 | `combined_age_gaps.csv` (cross-fitted age gaps) | 4.10 |
| (preprint) | `dnam/dnam_01_patient_clocks.R`, `dnam/dnam_02_reference_controls.R` | as above; controls from the GEO quantile-normalised betas | same files | preprint version, see CHANGES.md Nr. 6 |
| 01 | `scripts/01_fig1cf_mixed_models.R` | imaging tables | forest plots, `fig1c_*`, `fig1f_*` | Fig. 1C, 1F |
| 02 | `scripts/02_fig1b_alps_cpv_correlation.R` | imaging tables | scatter plot, `fig1b_*` | Fig. 1B |
| 03 | `scripts/03_fig1dg_medication_subgroups.R` | imaging tables | `fig1d_*`, `fig1g_*` | Fig. 1D, 1G |
| 04 | `scripts/04_fig2_inflammation_subgroups.R` | imaging tables | PCA, `fig2*` | Fig. 2B, 2D, 2E |
| 05 | `scripts/05_fig3_prs_subgroups.R` | imaging tables incl. PRS | `fig3*` | Fig. 3C–E |
| 06 | `scripts/06_fig4_structural_equation_models.R` | imaging tables | SEM reports, `fig4_*` | Fig. 4, Suppl. Fig. 1 |
| 07 | `scripts/07_fig8c_brain_age.R` | imaging tables + brain age | `fig8c_*` | Fig. 8C |
| 08 | `scripts/08_fig8d_dnam_age.R` | DNAm tables | `fig8d_*` | Fig. 8D |
| 09 | `scripts/09_fig2c_3b_continuous_models.R` | `all_data_0524_rest_corrected.xlsx` | `fig2c_*`, `fig3b_*` (tables and t-value heatmaps) | Fig. 2C, 3B |

The post-mortem analyses (pseudobulk generation in Python, statistics and figures in R) are in `postmortem/`, with their own README (data sources, order of execution, software versions).

The image processing steps (DTI-ALPS, CPV, brain-age model) are in `python/`, with their own README (order of execution, external tools, configuration). Their results were merged with the clinical, blood and genetic data into `all_data_0524.xlsx` (merge step not included).

`run_analysis.R` runs steps 01–09. The PRS and DNAm steps are run separately (they need raw genotype/methylation data, MATLAB and internet access for GEO/Ensembl). The PRS, the DNAm age gaps and the brain age estimates were added to the subject-level tables in `data/` (see below) before steps 01–09.

## Requirements

- **R** ≥ 4.2 (developed with R 4.2.3; tested with R 4.4.2). Packages:
  `dplyr`, `tidyr`, `readxl`, `readr`, `ggplot2`, `ggpubr`, `scales`, `patchwork`, `svglite`,
  `car`, `multcomp`, `emmeans`, `sandwich`, `MASS`, `lme4`, `lmerTest`, `robustlmm`, `parameters`,
  `broom.mixed`, `psych`, `lavaan` (paper: 0.7-3).
  For `prs/` and `dnam/` additionally: `biomaRt`, `minfi`, `ENmix`, `FlowSorted.Blood.EPIC`,
  `IlluminaHumanMethylationEPICmanifest`, `IlluminaHumanMethylationEPICanno.ilm10b4.hg19`,
  `GEOquery`, `data.table`, `impute` (Bioconductor), and `maxprobes` (GitHub: markgene/maxprobes;
  cross-reactive EPIC probes).
- **MATLAB** R2020b or newer (only for `prs/`; no toolboxes required) and `CStrAinBP` by Jan Simon (MATLAB File Exchange) on the MATLAB path.
- **Python** ≥ 3.10 with the packages in `python/requirements.txt`, plus FSL 6.0.1, dcm2niix, FreeSurfer and docker for the image processing (only for `python/`; details in `python/README.md`).

Installation of the R packages:

```r
install.packages(c("dplyr", "tidyr", "readxl", "readr", "ggplot2", "ggpubr", "scales", "patchwork",
                   "svglite", "car", "multcomp", "emmeans", "sandwich", "MASS", "lme4", "lmerTest",
                   "robustlmm", "parameters", "broom.mixed", "psych", "lavaan"))
# optional, for prs/ and dnam/:
install.packages("BiocManager")
BiocManager::install(c("biomaRt", "minfi", "ENmix", "FlowSorted.Blood.EPIC", "GEOquery", "impute",
                       "IlluminaHumanMethylationEPICmanifest",
                       "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
                       "minfiData"))                  # minfiData: needed to install maxprobes
install.packages("remotes")
remotes::install_github("markgene/maxprobes")
```

For exact package versions we recommend recording an `renv` lock file (`renv::init(); renv::snapshot()`).

## Data

The analyses expect the following files in `data/` (or in the folder passed with `--data`):

```
data/
├── all_data_0524_rest_corrected.xlsx  # one row per subject (115 SZ + 73 HC), see columns below
├── cpv_freesurfer.xlsx      # FreeSurfer/GMM choroid plexus volumes, SAME ROW ORDER as the main table
├── bag_all_20260713.xlsx    # brain age model output, matched by 'subject'
├── alldata_newDNAm.csv      # all_data_0524 + FreeSurfer CPV (+ *_etiv) + AgeGap_PCGrimAge + age_bloodsampling
│                            #   (the 188 in-house subjects, in rows 1-188)
├── controls_DNAm.csv        # external DNAm reference controls (GSE147740), same columns, group = "HC"
└── prs/                     # inputs of prs/ (Supplementary Table 3.xls, SNP_table_fix.csv, SNP_table_gt.csv)
```

Main columns of `all_data_0524_risk_allele_prs_callrate0.1.xlsx` (the study table `all_data_0524.xlsx`
with the PRS of `prs/`: corrected `rest` PRS, risk-allele dosages, missingness filter 0.1; CHANGES.md Nr. 1,
10, 11; file name set in `config/config.R`):

| Column | Meaning |
|---|---|
| `subject` | subject ID |
| `group` | `"SZ"` (patients) or `"HC"` (controls) |
| `age`, `gender` (numeric), `gender_factor` (`"male"`/`"female"`) | demographics |
| `eTIV` | total intracranial volume (mm³) |
| `alps_l`, `alps_r`, `alps_mean` | DTI-ALPS index left, right, bihemispheric |
| `cpv_l`, `cpv_r`, `cpv` (= `cpv_mean`) | deep-learning CPV (chp_seg), used as provided (normalisation done before this pipeline; the FreeSurfer/GMM CPV is divided by `eTIV` in the code) |
| `cpv_fs_gmm_l`, `cpv_fs_gmm_r` | FreeSurfer/GMM CPV (mm³; same values as in `cpv_freesurfer.xlsx`, read from here by step 09) |
| `il6`, `crp`, `platelets`, `leucocytes`, `monocytes`, `neutrophils`, `lymphocytes`, `PIV`, `SIRI`, `SII`, `NLR`, `MLR`, `PLR` | inflammatory markers (patients only) |
| `haloperidol_dose` | haloperidol-equivalent dose (mg/d; 0 = antipsychotic-free) |
| `bacs_total` | BACS total score |
| `immune`, `aging`, `reactiveOxygen`, `senescence`, `genomeMaintenance`, `rest` | pathway PRS (patients; from `prs/`) |

`cpv_freesurfer.xlsx`: `cpv_fs_all`, `cpv_fs_gmm_all`, `cpv_fs_l`, `cpv_fs_gmm_l`, `cpv_fs_r`, `cpv_fs_gmm_r` (mm³).
`bag_all_20260713.xlsx`: `subject`, `pred_age_raw`, `pred_age_from_linear_bias_model`, `pred_age_bias_corrected`, `brain_age_gap_residual`.

**Data availability:** Individual-level data cannot be shared publicly because participants did not consent to public data sharing; data are available from the corresponding author upon reasonable request and subject to a data use agreement and approval by the local ethics committee. External data are available from their sources: GWAS summary statistics of Trubetskoy et al. (2022, Nature 604:502–508, Supplementary Table 3); DNA methylation reference data GEO GSE147740; openBHB (brain-age training controls); post-mortem single-nucleus RNA-seq data GEO GSE254569 (Fröhlich et al., 2024; Gerstner et al., 2025) and PsychAD (Synapse syn68559919, controlled access).

## Usage

```bash
# statistics (Figures 1-4, 8C-D)
Rscript run_analysis.R --data /path/to/data --out results
Rscript run_analysis.R --data /path/to/data --only 03,05      # selected steps
Rscript run_analysis.R --data /path/to/data --out results_brain --style brain
#   figure labels in the style of the journal Brain (italic P, "2.4 x 10^-4", italic F/r, chi^2,
#   stars *P <= 0.05, **P <= 0.01, ***P <= 0.001 in the heatmaps); tables and text reports are identical

# PRS (MATLAB); step 3 (GO mapping) runs in R between steps 2 and 4
#   >> addpath('prs'); main_prs(config_prs(struct('inputDir','data/prs','outputDir','results/prs')))
Rscript prs/prs_03_go_mapping.R results/prs          # writes GOterms_glymphatic.csv; then call main_prs again
# Ensembl annotations change over time: to reproduce the published PRS, set goTermsDir in
# config_prs.m to the folder with the GO table used for the paper.

# DNA methylation age (controls: unpack GSE147740_RAW.tar from GEO into <geo_idat_dir>, ~16.5 GB)
Rscript dnam/dnam_01b_harmonised_pc_clocks.R <idat_dir> <sample_sheet.csv> <geo_idat_dir> results/dnam
Rscript dnam/dnam_03_age_gap.R results/dnam results/dnam
# preprint version (controls from the GEO quantile-normalised betas):
#   Rscript dnam/dnam_01_patient_clocks.R <idat_dir> <sample_sheet.csv> results/dnam
#   Rscript dnam/dnam_02_reference_controls.R <geo_dir> results/dnam
```

All paths and analysis parameters are set in `config/config.R` (R) and `prs/config_prs.m` (MATLAB).

## Outputs

- `results/figures/` – figure panels as PNG and SVG, named after the panel of the preprint and, where a panel has its own result table, with the same name as that table (e.g. `fig2d_alps_pc1_groups.{png,svg}` and `results/tables/fig2d_alps_pc1_groups.csv`). In Figures 8C/8D, `*_regression` are the scatter plots (predicted vs chronological age) and `*_groups` the violin plots of the age gap; the heatmaps of Figures 2C/3B are TIFF files.
- `results/tables/` – the numbers behind every panel in long format (`quantity`, `term`, `value`): model coefficients, overall group tests (`p_group`), one-sided FDR- or Dunnett-adjusted contrast p-values, contrast estimates, group means with 90% CIs, PCA loadings and scores, SEM estimates and fit indices.
- `results/text/` – printed reports of the age-regression contrasts (Figure 8C/D) and of the structural equation models (Figure 4, Supplementary Figure 1).

Statistical conventions (as in the paper): one-sided tests in the hypothesised direction (lower ALPS, higher CPV, higher brain/DNAm age gap) with 90% confidence intervals; continuous models of Figures 2C/3B adjusted for age, sex, eTIV and haloperidol-equivalent dose, with Benjamini–Hochberg FDR within each marker and panel; Dunnett tests for ordinary linear models; estimated-marginal-means contrasts with Benjamini–Hochberg FDR correction for robust linear models and models with HC3 standard errors. Data points in the figures are horizontally jittered (seeded, `plot_jitter_seed`), which does not affect any statistic.

## Citation

If you use this code, please cite the paper above (see also `CITATION.cff`). The code itself is archived at Zenodo: version 1.0.0, https://doi.org/10.5281/zenodo.24721013 (all versions: https://doi.org/10.5281/zenodo.24721012).

## Contact

Arnim Johannes Gaebler, Department of Psychiatry, Psychotherapy and Psychosomatics, RWTH Aachen University. Questions and problems: please open an issue at https://github.com/arnimgaebler/glymphatic-inflammaging-scz/issues.

## License

MIT License, see `LICENSE`. The post-mortem code in `postmortem/` (written by Malte Simon and Daniel Rosebrock, Evotec SE) is copyright Evotec SE and released under the same MIT licence with Evotec's consent.
