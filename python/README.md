# Imaging pipeline: DTI-ALPS, choroid plexus volume, brain age

Python scripts that produce the subject-level imaging measures of the in vivo cohort
(Section 4.4 and 4.9 of the paper). The image processing steps call external tools
(FSL, FreeSurfer, dcm2niix, docker) and were run on Linux; the brain-age model was
trained on Windows. All paths and parameters are set in one file:

```bash
cp config.example.yaml config.yaml     # then edit the paths
pip install -r requirements.txt
```

Every script accepts `--config <file>`; the per-subject imaging steps also accept
`--processes N` (parallel subjects).

## Order of execution

| Step | Script | Input | Output |
|---|---|---|---|
| ALPS-1 | `alps/01_preprocess_dwi.py` | DICOM `<subject>_DTI` | eddy-corrected DWI, rotated bvecs, b0 mask, `dti_*` (dtifit, `--save_tensor`) |
| ALPS-2 | `alps/02_register_t1_and_warp_rois.py` | DICOM `<subject>_3D`, `dti_FA`, MNI ROI masks | T1↔MNI (flirt + fnirt) and FA↔T1 (flirt) registrations; SCR/SLF ROIs in FA space (`--rois-only` repeats only the ROI transfer) |
| ALPS-3 | `alps/03_compute_alps_index.py` | `dti_tensor`, ROIs | `ALPS.csv` (diffusivities and ALPS index per hemisphere) |
| CPV-1 | `cpv/01_run_freesurfer.py` | T1 `co*.nii.gz` | FreeSurfer `recon-all` subjects |
| CPV-2 | `cpv/02_gmm_segmentation_volumes.py` | FreeSurfer subjects | GMM choroid plexus masks, `choroid_susan_volumes.xlsx` |
| CPV-3 | `cpv/03_chpseg_volumes_and_sienax.py` | T1 `t1.nii.gz` | chp_seg masks, SIENAX, `res.xlsx` (left/right CPV, brain volume) |
| BA-1 | `brain_age/train_brain_age_model.py` | CAT12 regional GM/CSF volumes of local and openBHB controls | `model/brain_age_model_{male,female}.pkl`, `res/brainage_results_hc_*.xlsx` |
| BA-2 | `brain_age/predict_brain_age.py` | patients' features, models | `res/brainage_results_sz_*.xlsx` |

ALPS-1 → ALPS-2 → ALPS-3 must run in this order; CPV-1 → CPV-2; BA-1 → BA-2. The ALPS,
CPV and brain-age results were merged with clinical, blood and genetic data into the
subject-level table used by the R analyses (bihemispheric ALPS mean, normalisation of
the CPV; this merge step is not included).

**Brain age, as implemented:** separate models for men and women; local controls and
openBHB controls are pooled and split into 5 folds (seed 154870); hyperparameters (C, γ, ε
of an RBF ε-SVR on z-scaled features) are selected by grid search on these folds, and
out-of-fold predictions are obtained with the selected hyperparameters on the same folds
(not nested; the out-of-fold MAE is slightly optimistic). The age bias is removed by
regressing out-of-fold predicted age on chronological age in the pooled controls; the BAG
is the residual. The final model is refitted on all controls and applied to the patients
with the same bias model.

## External tools

- FSL 6.0.1: `eddy_correct`, `fdt_rotate_bvecs`, `fslroi`, `bet`, `bet2`, `dtifit`, `flirt`, `fnirt`,
  `invwarp`, `convert_xfm`, `convertwarp`, `applywarp`, `fslstats`, `sienax`
- dcm2niix
- FreeSurfer (`recon-all`)
- docker image `kilianhett/chp_seg:1.0.1` (Eisma et al. 2024, https://github.com/hettk-/chp_seg)
- `run_gmm_chp_segmentation.py` from https://github.com/EhsanTadayon/choroid-plexus-segmentation
  (Tadayon et al. 2020; not included, set its location in `config.yaml`)
- Not included: CAT12 (12.7) / SPM12 r7771 feature extraction and the selection of the openBHB
  controls, which produce the brain-age input tables.

## Notes

- The ALPS ROI masks (`roi_dir`) are MNI152 1 mm masks of the superior corona radiata and
  superior longitudinal fasciculus per hemisphere; they are not part of this repository.
- `BrainAgeModel` (`brain_age/brainage_model.py`) keeps the class and field names of the
  published models so that their `.pkl` files can be loaded; `alpha`/`beta` are the slope and
  intercept of the age-bias model.
