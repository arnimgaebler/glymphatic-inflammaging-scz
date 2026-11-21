# Post-mortem single-nucleus RNA-seq analyses (Figures 5–7, 8B, Supplementary Figure 2, Supplementary Table 2)

Analysis code for the post-mortem part of the study: pseudobulk expression of astrocytes and microglia
from two public single-nucleus RNA-seq datasets of schizophrenia (SCZ) and control (CTR) donors,
the glymphatic dysfunction score (AQP4, DTNA, SNTA1, DMD), inflammation groups, and aging gene-set
scores (Sections 4.8.1–4.8.7 of the paper).

The code was written and run by the co-authors at Evotec (Hamburg/Munich). It runs on Evotec's internal
analysis platform (PanHunter). The files are published **as used for the corrected figures** (state
2026-11-04), without refactoring, so that they match the analyses exactly. The only edits are that Evotec-internal
paths are replaced by the placeholder `<data_dir>` and that one output file name was aligned (see "Running the code
outside Evotec"). The analyses were rerun after fixing a double log-normalisation (see "Changes relative to the
preprint" below).

## Data

| Cohort | Region | Donors used (CTR / SCZ) | Source | Access |
|---|---|---|---|---|
| OFC cohort of Fröhlich et al. (2024, Nat Neurosci 27:2021–2032, doi:10.1038/s41593-024-01742-z) and Gerstner et al. (2025, Sci Adv 11:eadq2290, doi:10.1126/sciadv.adq2290); called "Gerstner" in the code | OFC | 33 / 36 | GEO [GSE254569](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254569) (`GSE254569_adata_RNA.h5ad`) | open |
| PsychAD, HBCC cohort | DLPFC | 36 / 36 | Synapse [syn68559919](https://www.synapse.org/Synapse:syn68559919) | controlled access (data use agreement) |
| PsychAD, MSSM cohort | DLPFC | 23 / 23 | Synapse [syn68559919](https://www.synapse.org/Synapse:syn68559919) | controlled access (data use agreement) |

In total, 92 CTR and 95 SCZ donors. The aging gene sets come from Fröhlich et al. (2024), Supplementary
Table S9 (`41593_2024_1742_MOESM2_ESM.xlsx`, genes with adj. P < 0.05).

The pseudobulk matrices are not part of this repository. They can be regenerated from the sources above
with the scripts below. The PsychAD data are subject to the Synapse data use agreement.

## Pipeline

Python (scanpy) builds the pseudobulks. R (Seurat, sva, singscore) runs the statistics and figures.

| Step | Script | What it does |
|---|---|---|
| G1 | `python/gerstner_preprocessing/subset_to_{astrocytes,microglia,endo}.py` | split the Gerstner object by major cell type |
| G2 | `…/{astrocytes,microglia,endo}_cluster.lib_batch_batch.py` | Harmony integration (library batch × sex), Leiden clustering |
| G3 | `…/*_cluster.lib_batch_batch.filter_v1.py` | remove doublet clusters (co-expressing markers of several cell types), re-cluster |
| G4 | `…/*_cluster.lib_batch_batch.filter_v1.annotate.py` | annotate clusters (class / subclass / subtype) |
| G5 | `…/add_back_annot_big_object.py` | transfer the annotations to the full object; cells removed in G3 are labelled `doublets` |
| G6 | `…/generate_singlecell_object_for_PH.py` | single-cell object with raw counts for PanHunter |
| G7 | `…/make_subclass_pseudobulk.py` | pseudobulk = sum of raw counts per donor × subclass |
| G8 | `…/generate_ph_study_subclass.py` | remove the `doublets` subclass and pseudobulks with < 10 cells; write count matrix and sample table |
| P1 | `python/psychad_preprocessing/make_subclass_pseudobulk.py` | PsychAD pseudobulks (published annotation) per donor × subclass |
| P2 | `…/generate_ph_study_subclass.py` | ≥ 10-cell filter; count matrix and sample table |
| P3 | `…/add_final_neuropsych_diagnosis_to_sample_tables.R` | final diagnosis and comorbidity exclusion (see below) |
| R1 | `R/DimensionReduction_MergedMicroAstro.R` | load the Gerstner and PsychAD pseudobulks (Micro, Astro), keep CTR/SCZ, normalise (log, once), inflammation groups (Louvain, resolution 0.2), ComBat per cell type with cohort as batch → `seuratObj_joined_micro_astro_batch_cor.rds` |
| R2 | `R/Fig5_FigS2.R` | Figure 5, Supplementary Figure 2 (inflammation groups) |
| R3 | `R/Fig6.R` | Figure 6 (glymphatic genes by diagnosis and inflammation group) |
| R4 | `R/Fig7.R` | Figure 7 and Supplementary Table 2 (gene correlations with the glymphatic score) |
| R5 | `R/Fig8.R` | Figure 8B (aging gene-set scores by glymphatic group) and `STab_{astrocytes,microglia}_aging_slope_intersect_diff_test.csv` |
| R6 | `R/Combat_Sensitivity_Analysis_Aging_Signature.R` | sensitivity analysis of Figure 8B without ComBat, cohort as covariate (Supplement) |

`R/figure_libraries_and_functions.R` (packages, plotting helpers), `R/colour_map.csv` and
`R/ensembl_gene_map.csv` are read by the figure scripts.

Statistics. All models adjust for age, sex, PMI and pH.
- Figure 5E / Suppl. Fig. 2B: logistic regression of the inflammation group. Age enters in rounded decades.
- Figure 6: `lm` with cohort (`Source`) as a fixed effect, type-II F tests (`car::Anova`), and Dunnett contrasts
  vs CTR (`multcomp`). In Figure 6C the Dunnett-adjusted p-values are additionally FDR-corrected across the
  five genes.
- Figure 8B: `lm` on the ComBat-corrected scores (no cohort term), F test and Dunnett contrasts. The glymphatic
  groups are a median split of the glymphatic score **within SCZ**. Intercept (at age 26 y) and slope contrasts
  vs CTR come from `emmeans`/`emtrends` (Dunnett).
- Sensitivity analysis (R6): the same models on uncorrected data with cohort as a covariate.

Comorbidity criteria (P3, PsychAD only): SCZ donors are included only with SCZ alone or with tardive dyskinesia,
atherosclerotic cardiovascular disease or diabetes. Controls are included without neuropsychiatric diagnoses
(atherosclerotic or vascular pathology allowed). Donors with Braak stage ≥ 4 or CERAD ≥ 3 are excluded; donors
with Braak/CERAD "Not Measured" (mostly HBCC) are kept. All SCZ donors with vascular pathology also had
dementia/AD and are therefore excluded. Gerstner: donors with bipolar disorder, major depression or
schizoaffective disorder are excluded (no neuropathology data available).

## Running the code outside Evotec

The scripts were not written for standalone use. Before rerunning them, note the following:

- **Paths.** Evotec-internal paths are replaced by the placeholder `<data_dir>`; set it to your data directory
  before running. All scripts use the same layout below `<data_dir>`, so files written by one step are found by
  the next:
  - `<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/{Gerstner_2025_PMID40053590,PsychAD}/`:
    downloaded single-cell objects, cell-type subsets (`singlecell_objects/`), pseudobulk objects
    (`pseudobulk_objects/`);
  - `<data_dir>/shared/expr/sc-browser/`: single-cell object with raw counts (G6);
  - `<data_dir>/Transcriptomics/scPseudoBulk/`: pseudobulk count matrices (G8, P2);
  - `<data_dir>/shared/sampleTable.d/`: sample tables (G6, G8, P2, P3), read by R1 and R4;
  - `<data_dir>/aging_analysis/`: Fröhlich et al. (2024) Supplementary Table S9 (R5, R6).

  The R figure scripts additionally use `~/manuscript/{scripts,data,figures}/` (set at the top of each script).
- **Internal functions.** `R/DimensionReduction_MergedMicroAstro.R` and `R/Fig7.R` load pseudobulks through
  Evotec-internal code that is not part of this repository: the R package `transcriptomicsBase`, the platform
  configuration `<data_dir>/Apps/config.R` (sourced in line 16 of R1; it defines `projectObj`) and the function
  `loadSharedExpr` (called in `load_pb_study_into_seurat_obj`, R1 line 40). These calls are left unchanged. Outside
  Evotec, replace them by reading the count matrices (`scPseudobulk_count_matrix_<study>.csv`) and sample tables
  written in G8/P2.
- **Order of execution in R1.** Part 1 of `DimensionReduction_MergedMicroAstro.R` ends with a commented-out
  `saveRDS(sobj, 'seuratObj_joined_micro_astro.rds')` (to avoid overwriting the object used for the paper).
  Part 2 reads that file. On a fresh run, enable the `saveRDS` line once.
- **Inflammation groups.** R1 maps Louvain clusters `'0'` → Low and `'1'` → High at resolution 0.2. This was
  checked on the object used for the paper. With other package versions, check that there are exactly two
  clusters and that cluster `'1'` is the high-inflammation cluster.
- **Gerstner sample table.** G8 writes `sampleTable_PB_subclass_Gerstner_public_counts.xlsx` (line 80), the name
  that R1 (line 100) and R4 read. The script originally wrote the name with an extra `PseudoBulk_`;
  Evotec aligned it on 2026-11-06.
- **Hard-coded cluster IDs.** The doublet clusters in G3 and the annotations in G4 are hard-coded Leiden cluster
  IDs. They are valid only for the package versions below; with other versions, re-inspect the marker plots.
- `R/Combat_Sensitivity_Analysis_Aging_Signature.R` has no preamble. Run it after `R/Fig8.R` in the same R
  session (it uses `plots_dir` and the helper functions loaded there).

## Software versions

Versions as reported by Evotec. The Python versions were recorded in the current environment, which may
differ in minor versions from the one used for the original clustering. See `session_info/python_session_info.txt`.

- **R** 4.2.2: Seurat 5.3.0, sva 3.46.0, singscore 1.18.0, emmeans 2.0.2, multcomp 1.4-28, car 3.1-3,
  lme4 2.0-1, ComplexHeatmap 2.14.0, circlize 0.4.16, cowplot 1.2.0, ggpubr 0.6.3, gridExtra 2.3,
  patchwork 1.3.2, RColorBrewer 1.1-3, readxl 1.4.5, svglite 2.2.1, tidyverse 2.0.0,
  jj 0.0.0.9000 (`devtools::install_github('mathosi/jj')`).
- **Python** 3.10.12: scanpy 1.11.5, anndata 0.11.4, harmonypy 0.0.10, leidenalg 0.10.2, igraph 0.11.9,
  numpy 2.2.6, pandas 2.3.3, matplotlib 3.10.7, seaborn 0.13.2.

## Changes relative to the preprint

- **Single log-normalisation.** In the preprint version, the astrocyte and microglia assays were log-normalised a
  second time before ComBat. R1 now normalises once. All post-mortem results (Figures 5–8B) were recomputed.
  Direction and significance of the main findings are unchanged, but p-values differ slightly.
- Figure 6: `lm` with cohort as a fixed effect and F tests (as described in the Methods) instead of a mixed model
  with Wald χ² tests. The second correction across the five genes is now Benjamini–Hochberg.
- Figure 8B: median split of the glymphatic score within SCZ (previously across all donors). The Δ-intercept/Δ-slope
  tests are written to tables, with estimates, SEs and group sizes.
- Microglia (Gerstner): the line that removes the doublet clusters 9/10/11/13 in G3 (line 144) is now part of the
  script, as for astrocytes and endothelial cells. The object used for the paper already excluded these clusters
  (39,154 → 37,470 cells; confirmed by Evotec, 2026-11-06), so the results do not change.
- Gerstner pseudobulks: the `doublets` subclass and pseudobulks with < 10 cells are removed in G8.
- Supplementary Table 2: the column `Used_in_glymph_score` flags the four genes of the glymphatic score.
- New: ComBat sensitivity analysis (R6).
