"""Builds a demo CSV matrix for the "Try sample data" button until real
example trajectories are available."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .. import config

SAMPLE_FILENAME = "sample_matrix.csv"


def get_sample_csv_path() -> str:
    config.ensure_directories()
    path = config.SAMPLE_DIR / SAMPLE_FILENAME
    if not path.exists():
        _generate(path)
    return str(path)


def _generate(path) -> None:
    rng = np.random.default_rng(seed=7)
    n_residues, n_frames = 60, 100
    base = np.linspace(0, 4, n_frames)[None, :] + rng.normal(0, 0.4, size=(n_residues, n_frames))
    residue_offset = np.sin(np.linspace(0, 8, n_residues))[:, None] * 1.5
    matrix = np.clip(base + residue_offset, 0, None)
    pd.DataFrame(matrix).to_csv(path, index=False)
