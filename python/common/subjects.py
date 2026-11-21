"""Subject listing and per-subject parallel processing."""

import multiprocessing
import os
from typing import Callable, Iterable, List


def list_subject_dirs(root) -> List[str]:
    """Names of the subject folders in ``root``, sorted.

    Only directories are returned, so stray files (e.g. ``ALPS.csv``,
    ``.DS_Store``) are never treated as subjects, and the processing order is
    the same on every operating system.
    """
    return sorted(name for name in os.listdir(root)
                  if os.path.isdir(os.path.join(root, name)))


def parallel_map(func: Callable, items: Iterable, n_processes: int) -> list:
    """Apply ``func`` to every item, in a process pool if ``n_processes > 1``."""
    items = list(items)
    if n_processes <= 1:
        return [func(item) for item in items]
    with multiprocessing.Pool(processes=n_processes) as pool:
        return pool.map(func, items)
