"""Where data and runs live. Data never goes in the repository."""

from __future__ import annotations

import os
from pathlib import Path

DEFAULT_DATA_DIR = Path(r"D:\ambaliya-data")


def data_dir() -> Path:
    """Root folder for raw data, processed inputs and runs.

    The AMBALIYA_DATA environment variable overrides the default (D:\\ambaliya-data).
    """
    override = os.environ.get("AMBALIYA_DATA")
    return Path(override) if override else DEFAULT_DATA_DIR


def raw_dir() -> Path:
    """Downloads exactly as received."""
    return data_dir() / "raw"


def processed_dir() -> Path:
    """Inputs made by scripts from the raw data."""
    return data_dir() / "processed"


def runs_dir() -> Path:
    """One folder per model run."""
    return data_dir() / "runs"
