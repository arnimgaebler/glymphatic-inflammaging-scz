"""Step CPV-2: choroid plexus volume by FreeSurfer + Gaussian mixture model (Tadayon et al. 2020).

Runs the external script ``run_gmm_chp_segmentation.py``
(github.com/EhsanTadayon/choroid-plexus-segmentation, not included) for every
FreeSurfer subject and reads the left/right segmentation volumes with fslstats.
The volumes are divided by eTIV in the R part (``cpv_fs_gmm_*_etiv``).

Input : <freesurfer_subjects_dir>/<subject>/mri/aseg.mgz (step CPV-1)
Output: <freesurfer_subjects_dir>/<subject>/mri/{lh,rh}_choroid_susan_segmentation.nii.gz,
        <gmm_output_xlsx> (Subject, Left_Choroid_mm3, Right_Choroid_mm3, Total_Choroid_mm3, Status)
Requires: FSL (fslstats), the external GMM script and its dependencies, openpyxl

Usage: python cpv/02_gmm_segmentation_volumes.py [--config config.yaml]
"""

import argparse
import logging
import os
import subprocess
import sys

from openpyxl import Workbook
from openpyxl.styles import Font
from openpyxl.utils import get_column_letter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import add_config_argument, list_subject_dirs, load_config

log = logging.getLogger("glymph")

HEADERS = ["Subject", "Left_Choroid_mm3", "Right_Choroid_mm3", "Total_Choroid_mm3", "Status"]


def run_gmm_segmentation(freesurfer_dir: str, subject: str, gmm_script: str) -> bool:
    """Run the external GMM choroid plexus segmentation for one subject."""
    script_dir, script_name = os.path.split(os.path.abspath(gmm_script))
    log.info("GMM segmentation: %s", subject)
    try:
        result = subprocess.run(["python", script_name, freesurfer_dir, subject],
                                capture_output=True, text=True, cwd=script_dir)
    except OSError as err:
        log.error("%s: execution exception: %s", subject, err)
        return False
    if result.returncode != 0:
        log.error("%s: GMM run failed\n%s", subject, result.stderr[-500:])
        return False
    return True


def segmentation_volume(nii_path: str):
    """Volume (mm3, truncated to an integer) of the non-zero voxels of a mask; None if unavailable."""
    if not os.path.exists(nii_path):
        return None
    try:
        result = subprocess.run(["fslstats", nii_path, "-V"], capture_output=True, text=True, check=True)
        return int(float(result.stdout.strip().split()[1]))   # -V prints: <voxels> <mm3>
    except (subprocess.CalledProcessError, OSError, IndexError, ValueError):
        return None


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    cfg = load_config(args.config)["cpv"]
    freesurfer_dir = cfg["freesurfer_subjects_dir"]

    subjects = [s for s in list_subject_dirs(freesurfer_dir)
                if os.path.exists(os.path.join(freesurfer_dir, s, "mri", "aseg.mgz"))]
    if not subjects:
        log.error("No FreeSurfer subject folders found in %s", freesurfer_dir)
        return
    log.info("Found %d subjects", len(subjects))

    wb = Workbook()
    ws = wb.active
    ws.title = "Choroid Plexus Volume"
    for col, header in enumerate(HEADERS, 1):
        ws.cell(row=1, column=col, value=header).font = Font(bold=True)

    row = 2
    for subject in subjects:
        mri_dir = os.path.join(freesurfer_dir, subject, "mri")
        lh_mask = os.path.join(mri_dir, "lh_choroid_susan_segmentation.nii.gz")
        rh_mask = os.path.join(mri_dir, "rh_choroid_susan_segmentation.nii.gz")

        if not (cfg["gmm_skip_if_exists"] and os.path.exists(lh_mask) and os.path.exists(rh_mask)):
            if not run_gmm_segmentation(freesurfer_dir, subject, cfg["gmm_script"]):
                ws.cell(row=row, column=1, value=subject)
                ws.cell(row=row, column=5, value="GMM run failed")
                row += 1
                continue

        left_vol = segmentation_volume(lh_mask)
        right_vol = segmentation_volume(rh_mask)
        complete = left_vol is not None and right_vol is not None
        total_vol = left_vol + right_vol if complete else None
        status = "Success" if left_vol and right_vol else "File missing"

        for col, value in enumerate([subject, left_vol, right_vol, total_vol, status], 1):
            ws.cell(row=row, column=col, value=value)
        log.info("%-20s | Left: %6s | Right: %6s | Total: %6s | %s",
                 subject, left_vol, right_vol, total_vol, status)
        row += 1

    for col, width in enumerate([20, 18, 18, 18, 15], 1):
        ws.column_dimensions[get_column_letter(col)].width = width
    wb.save(cfg["gmm_output_xlsx"])
    log.info("Results saved to %s", cfg["gmm_output_xlsx"])


if __name__ == "__main__":
    main()
