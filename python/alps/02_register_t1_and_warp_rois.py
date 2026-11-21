"""Step ALPS-2: T1 registration and transfer of the ALPS ROIs into diffusion space (Section 4.4).

Per subject:
dcm2niix (T1) -> bet -> flirt + fnirt T1 -> MNI152 1 mm -> flirt FA -> T1 -> invwarp
(MNI -> T1) -> convert_xfm (T1 -> FA) -> convertwarp (MNI -> FA, kept for inspection)
-> applywarp of the four MNI ROI masks (SCRl, SCRr, SLFl, SLFr) into the subject's FA space.

Input : <dicom_root>/<subject>/<subject>_3D/ (DICOM), <results_root>/<subject>/<subject>_DTI/dti_FA.nii.gz,
        <roi_dir>/{SCRl,SCRr,SLFl,SLFr}.nii.gz
Output: <results_root>/<subject>/<subject>_3D/  mprage_brain*.nii.gz, T12MNI_cwarp, MNI2T1_cwarp,
        FA2T1.mat, T12FA.mat, MNI2FA_cwarp, SCRl/SCRr/SLFl/SLFr.nii.gz (ROIs in FA space)
Requires: dcm2niix, FSL 6.0.1 (bet, flirt, fnirt, invwarp, convert_xfm, convertwarp, applywarp)

Usage: python alps/02_register_t1_and_warp_rois.py [--config config.yaml] [--processes N] [--rois-only]
       --rois-only repeats only the ROI transfer with the existing registrations.
"""

import argparse
import functools
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import ToolError, add_config_argument, list_subject_dirs, load_config, parallel_map, run_tool

log = logging.getLogger("glymph")

ROI_MASKS = ["SCRl.nii.gz", "SCRr.nii.gz", "SLFl.nii.gz", "SLFr.nii.gz"]


def warp_rois(subject: str, cfg: dict) -> bool:
    """Transfer the four MNI ROI masks into the subject's FA space.

    Uses the inverse T1->MNI warp followed by the T1->FA affine (``applywarp``
    with the same options as for the published results).
    """
    res_path = os.path.join(cfg["results_root"], subject, subject + "_3D")
    fa_file = os.path.join(cfg["results_root"], subject, subject + "_DTI", "dti_FA.nii.gz")
    if not os.path.exists(fa_file):
        log.error("%s: dti_FA.nii.gz not found, ROIs not transferred", subject)
        return False
    try:
        for roi in ROI_MASKS:
            run_tool(["applywarp", "-i", os.path.join(cfg["roi_dir"], roi), "-o", roi,
                      "-r", fa_file, "-w", "MNI2T1_cwarp.nii.gz", "--postmat=T12FA.mat"], cwd=res_path)
    except ToolError as err:
        log.error("%s: %s", subject, err)
        return False
    return True


def register_subject(subject: str, cfg: dict) -> bool:
    """Run the T1 processing and registrations for one subject, then transfer the ROIs.

    A subject is skipped if all registrations and ROI masks already exist. An
    existing but incomplete output folder is processed again.
    """
    res_path = os.path.join(cfg["results_root"], subject, subject + "_3D")
    fa_file = os.path.join(cfg["results_root"], subject, subject + "_DTI", "dti_FA.nii.gz")
    source_path = os.path.join(cfg["dicom_root"], subject, subject + "_3D")
    expected = ["MNI2T1_cwarp.nii.gz", "T12FA.mat"] + ROI_MASKS
    if all(os.path.exists(os.path.join(res_path, f)) for f in expected):
        return True
    os.makedirs(res_path, exist_ok=True)
    template = cfg["mni_template"]

    t1_steps = [
        ["dcm2niix", "-x", "y", "-o", res_path, "-f", subject, source_path],
        ["bet", subject, "mprage_brain", "-R", "-f", str(cfg["t1_bet_fraction"]), "-g", "0", "-m"],
        ["flirt", "-ref", template, "-in", "mprage_brain.nii.gz", "-out", "mprage_brain_man.nii.gz",
         "-omat", "my_affine_transf.mat"],
        ["fnirt", "--in=mprage_brain.nii.gz", "--aff=my_affine_transf.mat", "--cout=T12MNI_cwarp.nii.gz",
         "--iout=T12MNI152_1mm_default", f"--ref={template}", "-v"],
    ]
    fa_steps = [
        ["flirt", "-in", fa_file, "-ref", "mprage_brain.nii.gz", "-omat", "FA2T1.mat", "-out", "FA2T1.nii.gz"],
        ["invwarp", "-w", "T12MNI_cwarp.nii.gz", "-o", "MNI2T1_cwarp", "-r", "mprage_brain.nii.gz"],
        ["convert_xfm", "-inverse", "FA2T1.mat", "-omat", "T12FA.mat"],
        ["convertwarp", "-o", "MNI2FA_cwarp", "-r", fa_file, "-w", "MNI2T1_cwarp.nii.gz",
         "--postmat=T12FA.mat"],
    ]
    try:
        for command in t1_steps:
            run_tool(command, cwd=res_path)
        if not os.path.exists(fa_file):
            log.error("%s: dti_FA.nii.gz not found, FA registration and ROIs skipped", subject)
            return False
        for command in fa_steps:
            run_tool(command, cwd=res_path)
    except ToolError as err:
        log.error("%s: %s", subject, err)
        return False
    return warp_rois(subject, cfg)


def main():
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__.splitlines()[0]))
    parser.add_argument("--processes", type=int, default=None, help="parallel subjects")
    parser.add_argument("--rois-only", action="store_true",
                        help="only transfer the ROI masks with existing registrations")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    config = load_config(args.config)
    cfg = config["alps"]
    n_processes = args.processes or config["processes"]

    subjects = list_subject_dirs(cfg["results_root"])
    worker = warp_rois if args.rois_only else register_subject
    ok = parallel_map(functools.partial(worker, cfg=cfg), subjects, n_processes)
    failed = [s for s, success in zip(subjects, ok) if not success]
    log.info("ROIs available for %d of %d subjects", len(subjects) - len(failed), len(subjects))
    if failed:
        log.warning("failed: %s", ", ".join(failed))


if __name__ == "__main__":
    main()
