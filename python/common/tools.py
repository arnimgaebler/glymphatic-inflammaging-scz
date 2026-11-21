"""Calling external command-line tools (FSL, FreeSurfer, dcm2niix, docker)."""

import logging
import subprocess
from typing import Optional, Sequence

log = logging.getLogger("glymph")


class ToolError(RuntimeError):
    """An external tool returned a non-zero exit code."""


def run_tool(command: Sequence[str], cwd: Optional[str] = None, capture: bool = False) -> str:
    """Run an external tool and fail loudly if it does not succeed.

    Parameters
    ----------
    command : sequence of str
        Program and arguments (no shell is used).
    cwd : str, optional
        Working directory. Several FSL calls write their outputs relative to it.
    capture : bool
        If True, return the tool's standard output (e.g. ``fslstats`` values).

    Returns
    -------
    str
        Standard output if ``capture`` is True, else an empty string.

    Raises
    ------
    ToolError
        If the tool exits with a non-zero code.
    """
    log.info("running: %s (cwd=%s)", " ".join(map(str, command)), cwd)
    result = subprocess.run(list(command), cwd=cwd, shell=False,
                            stdout=subprocess.PIPE if capture else None, text=capture)
    if result.returncode != 0:
        raise ToolError(f"{command[0]} failed with exit code {result.returncode}: "
                        f"{' '.join(map(str, command))}")
    return result.stdout if capture else ""
