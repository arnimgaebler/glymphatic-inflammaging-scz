"""Step ALPS-1: DWI preprocessing and diffusion tensor fit (Section 4.4).

FSL FDT default pipeline per subject:
dcm2niix -> eddy_correct (reference volume 0) -> fdt_rotate_bvecs -> b0 extraction
-> bet2 (b0 brain mask) -> dtifit --save_tensor.

Input : <dicom_root>/<subject>/<subject>_DTI/          (DICOM series)
Output: <results_root>/<subject>/<subject>_DTI/        <subject>.nii/.bvec/.bval, DWI_eddy.nii.gz,
        DWI_rotated.bvec, b0_brain_mask.nii.gz, dti_FA.nii.gz, dti_tensor.nii.gz, ...
Requires: dcm2niix, FSL 6.0.1 (eddy_correct, fdt_rotate_bvecs, fslroi, bet2, dtifit)

Usage: python alps/01_preprocess_dwi.py [--config config.yaml] [--processes N]
"""

import argparse
import functools
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import ToolError, add_config_argument, list_subject_dirs, load_config, parallel_map, run_tool

log = logging.getLogger("glymph")


def preprocess_subject(subject: str, cfg: dict) -> bool:
    """Convert, correct and fit the diffusion tensor for one subject.

    A subject is skipped if its tensor fit already exists. A subject whose
    output folder exists without a tensor fit (e.g. an interrupted run) is
    processed again.

    Returns
    -------
    bool
        True if the tensor fit exists afterwards.
    """
    res_path = os.path.join(cfg["results_root"], subject, subject + "_DTI")
    source_path = os.path.join(cfg["dicom_root"], subject, subject + "_DTI")
    if os.path.exists(os.path.join(res_path, "dti_tensor.nii.gz")):
        return True
    os.makedirs(res_path, exist_ok=True)

    steps = [
        ["dcm2niix", "-l", "y", "-v", "y", "-s", "y", "-o", res_path, "-f", subject, source_path],
        # eddy-current and motion correction, registration to volume 0
        ["eddy_correct", os.path.join(res_path, subject + ".nii"), "DWI_eddy.nii.gz", "0"],
        # rotate the gradient directions with the eddy_correct transforms
        ["fdt_rotate_bvecs", subject + ".bvec", "DWI_rotated.bvec", "DWI_eddy.ecclog"],
        ["fslroi", "DWI_eddy.nii.gz", "b0.nii.gz", "0", "1"],
        ["bet2", "b0.nii.gz", "b0_brain", "-f", str(cfg["b0_bet_fraction"]), "-m"],
        ["dtifit", "-k", "DWI_eddy.nii.gz", "-m", "b0_brain_mask.nii.gz", "-r", "DWI_rotated.bvec",
         "-b", subject + ".bval", "-o", "dti", "--save_tensor"],
    ]
    try:
        for command in steps:
            run_tool(command, cwd=res_path)
    except ToolError as err:
        log.error("%s: %s", subject, err)
        return False
    return True


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    parser.add_argument("--processes", type=int, default=None, help="parallel subjects")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    config = load_config(args.config)
    cfg = config["alps"]
    n_processes = args.processes or config["processes"]

    subjects = list_subject_dirs(cfg["dicom_root"])
    ok = parallel_map(functools.partial(preprocess_subject, cfg=cfg), subjects, n_processes)
    failed = [s for s, success in zip(subjects, ok) if not success]
    log.info("tensor fit available for %d of %d subjects", len(subjects) - len(failed), len(subjects))
    if failed:
        log.warning("failed: %s", ", ".join(failed))


if __name__ == "__main__":
    main()
