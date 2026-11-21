"""Step ALPS-3: DTI-ALPS index per hemisphere (Section 4.4; Taoka et al. 2017).

ALPS = mean(Dxx_proj, Dxx_assoc) / mean(Dyy_proj, Dzz_assoc), with the diagonal
tensor elements Dxx (left-right), Dyy (anterior-posterior) and Dzz (inferior-superior)
averaged in the projection-fibre ROI (superior corona radiata, SCR) and the
association-fibre ROI (superior longitudinal fasciculus, SLF) of each hemisphere.
The bihemispheric mean (alps_mean) is formed in the subject-level table used by the R part.

Input : <results_root>/<subject>/<subject>_DTI/dti_tensor.nii.gz (dtifit --save_tensor; volumes
        0..5 = Dxx, Dxy, Dxz, Dyy, Dyz, Dzz), <results_root>/<subject>/<subject>_3D/{SCR,SLF}{l,r}.nii.gz
Output: <results_root>/<subject>/<subject>_3D/{Dxx,Dyy,Dzz}.nii.gz,
        <results_root>/ALPS.csv  (subject, D_xassoc_L, D_xproj_L, D_yproj_L, D_zassoc_L, ALPS_L,
                                  D_xassoc_R, D_xproj_R, D_yproj_R, D_zassoc_R, ALPS_R)
Requires: FSL 6.0.1 (fslroi, fslstats)

Usage: python alps/03_compute_alps_index.py [--config config.yaml]
"""

import argparse
import csv
import logging
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import ToolError, add_config_argument, list_subject_dirs, load_config, run_tool

log = logging.getLogger("glymph")

# Volume index of the diagonal tensor elements in dti_tensor.nii.gz
TENSOR_VOLUMES = {"Dxx": 0, "Dyy": 3, "Dzz": 5}
COLUMNS = ["subject",
           "D_xassoc_L", "D_xproj_L", "D_yproj_L", "D_zassoc_L", "ALPS_L",
           "D_xassoc_R", "D_xproj_R", "D_yproj_R", "D_zassoc_R", "ALPS_R"]


def mean_in_mask(image: str, mask: str, cwd: str) -> str:
    """Mean of ``image`` over the non-zero voxels of ``mask`` (``fslstats -k -M``), as printed by FSL."""
    return run_tool(["fslstats", image, "-k", mask, "-M"], cwd=cwd, capture=True).split()[0]


def alps_index(d_xassoc: str, d_xproj: str, d_yproj: str, d_zassoc: str) -> float:
    """ALPS index from the four ROI diffusivities; NaN if the denominator is zero."""
    denominator = float(d_yproj) + float(d_zassoc)
    if denominator == 0:
        return math.nan
    return (float(d_xassoc) + float(d_xproj)) / denominator


def hemisphere_values(hemi: str, cwd: str) -> list:
    """Diffusivities and ALPS index for one hemisphere ('l' or 'r')."""
    d_xassoc = mean_in_mask("Dxx", f"SLF{hemi}.nii.gz", cwd)
    d_zassoc = mean_in_mask("Dzz", f"SLF{hemi}.nii.gz", cwd)
    d_xproj = mean_in_mask("Dxx", f"SCR{hemi}.nii.gz", cwd)
    d_yproj = mean_in_mask("Dyy", f"SCR{hemi}.nii.gz", cwd)
    alps = alps_index(d_xassoc, d_xproj, d_yproj, d_zassoc)
    return [d_xassoc, d_xproj, d_yproj, d_zassoc, str(alps)]


def subject_row(subject: str, results_root: str):
    """Extract the tensor diagonal and compute the ALPS row of one subject (None if not possible)."""
    dti_path = os.path.join(results_root, subject, subject + "_DTI")
    d3_path = os.path.join(results_root, subject, subject + "_3D")
    if not os.path.isdir(d3_path):
        log.warning("%s: no _3D folder, skipped", subject)
        return None
    missing = [m for m in ("SCRl", "SCRr", "SLFl", "SLFr")
               if not os.path.exists(os.path.join(d3_path, m + ".nii.gz"))]
    if missing:
        log.warning("%s: ROI masks missing (%s), skipped", subject, ", ".join(missing))
        return None
    try:
        for name, volume in TENSOR_VOLUMES.items():
            run_tool(["fslroi", os.path.join(dti_path, "dti_tensor"), name, str(volume), "1"], cwd=d3_path)
        row = [subject] + hemisphere_values("l", d3_path) + hemisphere_values("r", d3_path)
    except (ToolError, IndexError, ValueError) as err:
        log.error("%s: %s", subject, err)
        return None
    if "nan" in (row[5], row[10]):
        log.warning("%s: zero denominator, ALPS set to NaN", subject)
    return row


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    cfg = load_config(args.config)["alps"]
    results_root = cfg["results_root"]

    subjects = list_subject_dirs(results_root)
    rows = []
    for i, subject in enumerate(subjects, start=1):
        log.info("%d/%d %s", i, len(subjects), subject)
        row = subject_row(subject, results_root)
        if row is not None:
            rows.append(row)

    out_file = os.path.join(results_root, cfg["output_csv"])
    with open(out_file, "w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    log.info("ALPS index written for %d of %d subjects: %s", len(rows), len(subjects), out_file)


if __name__ == "__main__":
    main()
