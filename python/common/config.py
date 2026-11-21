"""Loading of the pipeline configuration (``config.yaml``).

All paths and analysis parameters of the Python part live in one YAML file.
Copy ``config.example.yaml`` to ``config.yaml`` and edit the paths, or pass
another file with ``--config``.
"""

import argparse
from pathlib import Path

import yaml

PYTHON_ROOT = Path(__file__).resolve().parent.parent


def add_config_argument(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Add the common ``--config`` option to a command-line parser."""
    parser.add_argument(
        "--config", default=None,
        help="YAML configuration file (default: python/config.yaml, "
             "falling back to python/config.example.yaml)")
    return parser


def load_config(path=None) -> dict:
    """Read the YAML configuration.

    Parameters
    ----------
    path : str or Path, optional
        Configuration file. If omitted, ``python/config.yaml`` is used, or
        ``python/config.example.yaml`` if no local configuration exists.

    Returns
    -------
    dict
        Nested configuration dictionary (sections ``alps``, ``cpv``, ``brain_age``).
    """
    if path is None:
        path = PYTHON_ROOT / "config.yaml"
        if not path.exists():
            path = PYTHON_ROOT / "config.example.yaml"
    with open(path, encoding="utf-8") as f:
        return yaml.safe_load(f)
