"""Step CPV-3: choroid plexus volume by deep-learning segmentation, plus SIENAX brain volume.

Method 1 of Section 4.4 (Eisma et al. 2024; docker image of github.com/hettk-/chp_seg).
For every subject the segmentation container is run on the T1 image, the left
(label 1) and right (label 2) choroid plexus volumes are read with fslstats, and
SIENAX is run to obtain the unnormalised brain volume (GM + WM, line ``BRAIN`` of
the SIENAX report).

Input : <chpseg_input_root>/<subject>/t1.nii.gz
Output: <chpseg_results_root>/<subject>/t1/t1_chp_mask.nii.gz, <chpseg_results_root>/<subject>/sienax/,
        <chpseg_output_xlsx> (subject, left_volume, right_volume, brain_volume; mm3)
Requires: docker (image kilianhett/chp_seg:1.0.1), FSL 6.0.1 (fslstats, sienax), openpyxl

Usage: python cpv/03_chpseg_volumes_and_sienax.py [--config config.yaml]
"""

import argparse
import logging
import os
import sys

import openpyxl

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import ToolError, add_config_argument, list_subject_dirs, load_config, run_tool

log = logging.getLogger("glymph")


def segment_choroid_plexus(subject: str, cfg: dict) -> None:
    """Run the chp_seg container for one subject."""
    in_path = os.path.join(cfg["chpseg_input_root"], subject)
    out_path = os.path.join(cfg["chpseg_results_root"], subject)
    os.makedirs(out_path, exist_ok=True)
    run_tool(["docker", "run", "-v", in_path + ":" + "/data/in", "-v", out_path + ":" + "/data/out",
              cfg["chpseg_docker_image"], "--sequence_type", "T1", "--name_pattern", "t1.nii.gz"],
             cwd=out_path)


def label_volume(mask_file: str, label: int, cwd: str) -> float:
    """Volume (mm3) of one integer label of a segmentation (``fslstats -l -u -V``)."""
    out = run_tool(["fslstats", mask_file, "-l", str(label - 0.5), "-u", str(label + 0.5), "-V"],
                   cwd=cwd, capture=True)
    return float(out.split()[-1])


def sienax_brain_volume(t1_file: str, sienax_path: str):
    """Run SIENAX and return the unnormalised brain volume (mm3); None if not reported."""
    os.makedirs(sienax_path, exist_ok=True)
    run_tool(["sienax", t1_file, "-o", sienax_path], cwd=sienax_path)
    with open(os.path.join(sienax_path, "report.html"), "r", encoding="utf-8") as f:
        for line in f.read().strip().split("\n"):
            if line.startswith("BRAIN"):
                return float(line.split()[-1])
    return None


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    cfg = load_config(args.config)["cpv"]
    results_root = cfg["chpseg_results_root"]

    for subject in list_subject_dirs(cfg["chpseg_input_root"]):
        try:
            segment_choroid_plexus(subject, cfg)
        except ToolError as err:
            log.error("%s: %s", subject, err)

    wb = openpyxl.Workbook()
    sheet = wb.active
    for col, header in enumerate(["subject", "left_volume", "right_volume", "brain_volume"], 1):
        sheet.cell(row=1, column=col).value = header

    row = 2
    for subject in list_subject_dirs(results_root):
        process_path = os.path.join(results_root, subject, "t1")
        mask_file = os.path.join(process_path, "t1_chp_mask.nii.gz")
        if not os.path.exists(mask_file):
            log.error("%s: no segmentation found, skipped", subject)
            continue
        try:
            left = label_volume(mask_file, 1, process_path)
            right = label_volume(mask_file, 2, process_path)
            brain = sienax_brain_volume(os.path.join(cfg["chpseg_input_root"], subject, "t1.nii.gz"),
                                        os.path.join(results_root, subject, "sienax"))
        except (ToolError, OSError, IndexError, ValueError) as err:
            log.error("%s: %s", subject, err)
            continue
        if brain is None:
            log.warning("%s: no BRAIN line in the SIENAX report, brain volume left empty", subject)
        for col, value in enumerate([subject, left, right, brain], 1):
            sheet.cell(row=row, column=col).value = value
        row += 1

    out_file = cfg["chpseg_output_xlsx"]
    if os.path.exists(out_file):
        os.remove(out_file)
    wb.save(out_file)
    log.info("Volumes of %d subjects written to %s", row - 2, out_file)


if __name__ == "__main__":
    main()
