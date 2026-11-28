# Changes relative to the code behind the preprint

The scripts in this repository were refactored from the analysis scripts used for the preprint
(Tan et al., bioRxiv 2026). Refactoring kept the results identical; this was checked by running
the original and the refactored code on the same data and comparing all result tables.
The changes below are the exceptions: corrections that change results, and robustness fixes
that change nothing for the study data but protect other users.

## Corrections that change results

1. **"Rest" PRS (Section 4.6; Figure 3B).** The paper defines the rest PRS as the loci whose genes
   match none of the pathways. The original code excluded every locus with *any* GO term of
   interest, so loci annotated only with cerebrospinal-fluid or proteostasis terms entered no
   PRS (in the study data one genotyped locus: index SNP rs62291002, gene CCDC39, annotated only
   with a cerebrospinal-fluid term). The rest PRS now contains all genotyped index SNPs that are not in the
   immune, senescence, reactive-oxygen or genome-maintenance pathway. All other PRS are unchanged.
   Figure 3B (rest) is recomputed with the corrected score; the analyses read the study table with
   the corrected rest PRS (`all_data_0524_rest_corrected.xlsx`, set in `config/config.R`). Because the
   FDR correction of Figure 3B spans the immune, aging and rest PRS, the FDR-corrected p-values of
   immune and aging can change slightly as well.
2. **Direction of the one-sided tests in Figures 2C/3B.** One-sided p-values were computed as
   `pt(-|t|)`, i.e. in the direction of the observed effect, so effects opposite to the hypothesis
   received small p-values. They are now computed with the hypothesised tail (DTI-ALPS: β < 0;
   CPV: β > 0) and enter the FDR correction accordingly. This change is part of the final
   version of the analysis script.
3. **Covariates and sample of the aging sub-pathway models (Figure 3B).** An earlier version
   fitted these models without covariates and excluded two patients; they now use the same
   covariates (age, sex, eTIV, haloperidol-equivalent dose) and sample as the other PRS models.
   As 2., this is the final version of the analysis script.
4. **Hemisphere-wise composite CPV (Figure 1F).** The left and right composite CPV were
   z-standardised separately, so both hemispheres had mean 0 and the hemisphere effect in the
   robust mixed model was ≈ 0 by construction. Left and right are now standardised jointly (one
   mean and SD over both hemispheres, for each input volume and for the composite), so that a
   true difference between the hemispheres is preserved. The bihemispheric composite CPV used in
   all other figures is unchanged.
5. **Confidence interval of gender in Figures 1C/1F.** Gender has no directed hypothesis and is
   tested two-sided, but was drawn with the 90% CI used for the one-sided terms. It is now drawn
   with a 95% CI. Estimates and p-values are unchanged.
   The hemisphere effect for CPV (Figure 1F, "Right Side") was tested one-sided (right > left). The
   side of the choroid plexus asymmetry depends on the segmentation method, so no direction is
   assumed: it is now tested two-sided with a 95% CI. The other one-sided tests are unchanged.
6. **Identical DNA methylation preprocessing for patients and reference controls (Section 4.10;
   Figure 8D).** In the preprint the patients' PC clocks were computed from raw IDAT files (Noob,
   detection/SNP/cross-reactive probe filtering, `ENmix::methscore`), the controls' from the
   quantile-normalised beta values deposited in GEO (GSE147740) without probe filtering. A technical
   offset between the two pipelines would shift the DNAm age gap of all patients relative to the
   controls. `dnam/dnam_01b_harmonised_pc_clocks.R` now processes the GSE147740 IDAT files with the
   same pipeline as the patients and uses one common CpG set (detected in all samples of both groups).
   The PC-clock computation is identical to `ENmix::methscore(normalize = TRUE)` (checked: zero
   difference on test arrays). The DNAm age gaps and Figure 8D are recomputed; the preprint scripts
   (`dnam_01`, `dnam_02`) are kept for reference. With the harmonised pipeline, 111 patients and
   1031 controls (preprint: 1024) enter the age-gap model; `scripts/08` reads
   `alldata_newDNAm_harmonised.csv` and `controls_DNAm_harmonised.csv`. PCPhenoAge, which the
   paper does not analyse, is no longer computed or output by the DNAm scripts.
7. **One-sided p-values of the structural equation models (Section 4.7; Figure 4, Supplementary
   Figure 1).** The paper reports one-sided p-values for the paths, but the SEM script only
   produced lavaan's two-sided p-values; they were halved by hand for the figures. The script now
   computes the one-sided p-values itself with a fixed hypothesised direction per path
   (inflammation → ALPS: β < 0; inflammation → CPV: β > 0; ALPS → CPV and CPV → ALPS: β < 0;
   CPV → BACS: β < 0; ALPS → BACS: β > 0): p/2 if the estimate points in the hypothesised
   direction, 1 − p/2 otherwise. They are appended to the text reports and written to
   `results/tables/fig4_sem_one_sided_p.csv`. Estimates, fit measures and likelihood-ratio tests
   are unchanged.
8. **Group sizes and confidence intervals in the group-comparison figures (Figure 8D).** The
   group summaries (n, mean, 90% CI) counted all rows of a group, including rows without an outcome
   value. For the DNAm controls this included the in-house controls without DNAm data (n = 1104
   instead of 1031), so the controls' CI was slightly too narrow. n now counts rows with a value.
   Model estimates and tests are unaffected; other figures change only where an outcome is missing.
9. **Post-mortem analyses (Section 4.8; Figures 5–8B).** The post-mortem code in `postmortem/` is the
   corrected version by the co-authors at Evotec: single instead of double log-normalisation before ComBat
   (all post-mortem results recomputed), linear models with F tests in Figure 6, median split within SCZ
   in Figure 8B, doublet removal for Gerstner microglia, and a new ComBat sensitivity analysis. Details are
   in `postmortem/README.md`. With Evotec's agreement (2026-11-06), Evotec-internal paths are replaced by the
   placeholder `<data_dir>`, and the Gerstner sample-table name written in G8 now matches the one read in R.
10. **Allele orientation of all pathway PRS (Section 4.6; Figure 3).** The PRS weights each index SNP
    with log(OR) of its risk allele (an OR < 1 is replaced by 1/OR) and should therefore count risk
    alleles. The genotype table, however, is not harmonised to the risk allele: REF is the GWAS
    allele A1 (the allele the OR of Trubetskoy et al. refers to) and ALT = A2 for every SNP, and the
    original code counted the ALT allele. For SNPs with OR(A1) > 1 (about half) the protective allele
    was therefore counted. `prs/prs_01_filter_snps.m` now derives the risk allele from A1/A2 and the
    OR and uses its dosage (`SNP_table_riskdose.csv`; per-SNP orientation in
    `SNP_allele_orientation.csv`). Alleles not matching the GWAS (second ALT allele of a multi-allelic
    site) are excluded. All six pathway PRS and every analysis using them change (Figure 3; tables read
    `all_data_0524_risk_allele_prs_callrate0.1.xlsx`, see Nr. 11). `config_prs(struct('alignToRiskAllele', false))` reproduces
    the preprint PRS. Check against an independent genome-wide PRS (PRS-CS, computed in Bonn for 136 of
    the genotyped samples): the score over all 279 genotyped index SNPs correlated at ρ = −0.19 with it
    in the original orientation and at ρ = +0.47 after correction.
11. **Genotype missingness filter for the PRS (Section 4.6; Figure 3).** The preprint PRS used all
    genotyped index SNPs and all samples. Index SNPs with ≥ 10 % missing genotypes and samples with
    ≥ 10 % missing genotypes are now excluded (missing rates computed on the unfiltered genotype table,
    as in the original threshold variant of the analysis code, which this reproduces exactly). In the
    study data 219 of 279 index SNPs (217 after Nr. 10) and 139 of 146 samples remain; 4 patients of the
    study table lose their PRS (104 instead of 108 patients with PRS). The unfiltered PRS are obtained with
    `config_prs(struct('maxSnpMissingRate', Inf, 'maxSampleMissingRate', Inf))`.

## Behaviour-preserving changes

- PRS pipeline: the loops over several SNP and sample call-rate thresholds were replaced by one
  missingness filter with two parameters (`maxSnpMissingRate`, `maxSampleMissingRate` in
  `prs/config_prs.m`; default 0.1 / 0.1, see Nr. 11). Output file names lose the threshold suffix.
  With Inf / Inf the preprint PRS (threshold 1) are reproduced, except that an index SNP without any
  valid genotype would now be kept (none in the study data).
- `run_analysis.R --imaging <file>` runs the analyses with another study table (sensitivity analyses).
- Statistics: one script per figure with shared functions in `R/`; scripts no longer depend on
  objects left in the R session by other scripts; all paths in `config/config.R`.
- Assertions instead of silent assumptions: the FreeSurfer CPV table must have the same subject
  order as the main table; controls must have no values of patient-only grouping variables
  (inflammatory markers, PRS); a warning is issued if the sign convention of PC1 does not hold.
- Figure file names follow the panel numbering of the preprint (`fig1c_alps_forest`, `fig2d_alps_pc1_groups`,
  `fig8d_dnam_age_alps_regression`, ...; same name as the panel's result table where there is one). The
  original names partly carried the old figure numbers (`Figure7C_*`/`Figure7D_*` for Figures 8C/8D, with
  "violin" in the name of the scatter plots), dates or no figure number. Every panel is now written as PNG
  and SVG. Post-mortem code: the marker heatmap and the full forest plot are named `SFig2A_*`/`SFig2B_*`
  (Supplementary Figure 2; previously `FigS1_*`), and the bar plot of Figure 5D is written to the Figure 5
  folder instead of the working directory.
- Figures that overwrote each other now have separate file names (heatmaps of Figure 2C/3B,
  including a separate legend file); result tables of every panel are written to
  `results/tables/`.
- Structural equation models (Figure 4, Supplementary Figure 1): the script reads the in vivo
  imaging tables (as Figure 2) instead of the DNA methylation tables, and no longer reads brain
  age data; neither entered the models. Only the four models of the preprint are fitted. The
  estimates are unchanged; lavaan's reported total number of rows no longer includes the external
  DNAm controls (the number of observations used is unchanged).
- Figure labels: all p-values follow one style (three decimals; below 0.001 scientific notation
  with one decimal, e.g. 2.5e-04), including the forest plots of Figures 1C/1F and the
  correlation label of Figure 1B. The Figure 1B label is drawn inside the panel ("R = " was
  clipped for negative correlations). The Figure 2C legend file contains only the colour legend
  (previously the upper part of the CPV heatmap was included). Forest plots: confidence intervals
  reaching beyond the axis range are cut at the panel edge instead of being dropped; the CPV axis
  starts at -0.4; the interaction is labelled "SCZ: Right Side" in both figures.
- Optional journal style of the figure labels (`--style brain` in `run_analysis.R`, or
  `figure_style` in `config/config.R`): italic upper-case *P*, exponents as "2.4 × 10⁻⁴", italic *F*
  and *r*, "χ²-test", and heatmap stars *P* ≤ 0.05 / ≤ 0.01 / ≤ 0.001 (FDR). The age-regression
  subtitle is labelled "*F*-test (full vs reduced model)", which is what it is (the preprint style
  calls it "LRT"). Default is the preprint style; tables and text reports are identical in both styles.
  In the Brain style the group-test subtitle of the violin plots is centred over the whole figure and
  set 10% smaller (long labels such as "*P* = 3.9 × 10⁻⁵" were cut off), and the p-values of the
  forest plots are left-aligned in a wider column. The bracket labels of the violin plots show the
  exact *P* followed by significance stars (*P* ≤ 0.05 \*, ≤ 0.01 \*\*, ≤ 0.001 \*\*\*), e.g.
  "*P* = 0.004\*\*"; group-test subtitles and forest-plot columns keep the exact *P* only. In the
  medication panels (Figure 1D/G) the upper bracket is set higher, so that it no longer runs through
  the label of the lower bracket.
- Image processing (`python/`):
  - SIENAX brain volume and ALPS values are no longer carried over from the previous subject
    (missing `BRAIN` line in the SIENAX report → empty field; zero denominator → NaN);
  - a subject is skipped only if its outputs are complete (previously: if its output folder
    existed, also after an aborted run);
  - a failing tool call is logged for that subject instead of aborting the whole run;
    `ALPS.csv` requires all four ROI masks; its header no longer ends with an empty field;
  - GMM volumes: a missing hemisphere no longer crashes the run, and the total is left empty
    instead of counting the missing hemisphere as 0;
  - subject lists are sorted and contain folders only; the T1 file is chosen deterministically
    (warning if several candidates exist); volumes in `res.xlsx` are stored as numbers;
  - plots are saved as PNG instead of being shown interactively (`--show-plots` to show them);
  - removed: the `mri_surf2surf` 500-parcel annotation (belongs to a different analysis) and an
    unused brain-age training variant; the brain-age code comment that called the tuning "nested"
    was corrected (it is not nested).
