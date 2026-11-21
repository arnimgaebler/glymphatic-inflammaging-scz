"""Step CPV-1: FreeSurfer reconstruction of the T1 images (input of the GMM method, Section 4.4).

Input : <freesurfer_input_root>/<subject>/T1/co*.nii.gz   (cropped/reoriented T1)
Output: <freesurfer_subjects_dir>/<subject>/                (recon-all -all)
Requires: FreeSurfer (recon-all)

Subjects with a completed reconstruction (scripts/recon-all.done) are skipped.
Subjects with an existing but incomplete folder are reported and skipped; delete
the folder to process them again (recon-all refuses to overwrite it).

Usage: python cpv/01_run_freesurfer.py [--config config.yaml] [--processes N]
"""

import argparse
import functools
import logging
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import ToolError, add_config_argument, list_subject_dirs, load_config, parallel_map, run_tool

log = logging.getLogger("glymph")


def find_t1_file(folder: str):
    """The T1 image ``co*.nii.gz`` in ``folder`` (first in alphabetical order; warns if several)."""
    if not os.path.isdir(folder):
        raise ValueError(f"Path {folder} is not a valid folder")
    candidates = sorted(f for f in os.listdir(folder) if f.startswith("co") and f.endswith(".nii.gz"))
    if len(candidates) > 1:
        log.warning("%s: several co*.nii.gz files, using %s", folder, candidates[0])
    return os.path.abspath(os.path.join(folder, candidates[0])) if candidates else None


def reconstruct_subject(subject: str, cfg: dict) -> bool:
    """Run ``recon-all -all`` for one subject."""
    t1_file = find_t1_file(os.path.join(cfg["freesurfer_input_root"], subject, "T1"))
    if not t1_file:
        log.error("%s: no co*.nii.gz file found", subject)
        return False
    try:
        run_tool(["recon-all", "-s", subject, "-i", t1_file, "-all"])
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
    cfg = config["cpv"]
    n_processes = args.processes or config["processes"]

    os.environ["SUBJECTS_DIR"] = cfg["freesurfer_subjects_dir"]
    os.environ["OMP_NUM_THREADS"] = str(cfg["freesurfer_omp_threads"])
    subjects_dir = cfg["freesurfer_subjects_dir"]

    tasks = []
    for subject in list_subject_dirs(cfg["freesurfer_input_root"]):
        subject_dir = os.path.join(subjects_dir, subject)
        if os.path.exists(os.path.join(subject_dir, "scripts", "recon-all.done")):
            continue
        if os.path.exists(subject_dir):
            log.warning("%s: incomplete FreeSurfer folder exists, skipped (delete it to rerun)", subject)
            continue
        tasks.append(subject)
    log.info("%d subjects to reconstruct", len(tasks))
    parallel_map(functools.partial(reconstruct_subject, cfg=cfg), tasks, n_processes)


if __name__ == "__main__":
    main()
