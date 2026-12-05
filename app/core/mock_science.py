"""Temporary stand-ins for traj2pdb and pdb2csv until the scientific core is
connected. Those two steps need mdtraj and the original PDB parsing, so this
module does not try to reproduce them.

The numbers are not scientific results. They are deterministic (fixed seed)
and only keep the web pipeline runnable end to end."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .errors import TrajMapError

MOCK_DEFAULT_N_FRAMES = 100
MOCK_DEFAULT_N_RESIDUES = 60


def traj2pdb(topology_path: str, trajectory_path: str, stride: int, output_pdb_path: str) -> dict:
    if stride < 1:
        raise TrajMapError("stride must be at least 1.")

    # No mdtraj read. A placeholder PDB keeps the rest of the pipeline intact.
    with open(output_pdb_path, "w", encoding="utf-8") as fh:
        fh.write(
            "REMARK  MOCK OUTPUT — trajmap_core.traj2pdb is not integrated yet\n"
            f"REMARK  topology={topology_path} trajectory={trajectory_path} stride={stride}\n"
            "END\n"
        )

    return {
        "n_frames": MOCK_DEFAULT_N_FRAMES,
        "n_atoms": MOCK_DEFAULT_N_RESIDUES * 4,
        "n_residues": MOCK_DEFAULT_N_RESIDUES,
        "mocked": True,
    }


def pdb2csv(pdb_path: str, output_csv_path: str, n_residues: int) -> dict:
    if n_residues < 1:
        raise TrajMapError("n_residues must be a positive number.")

    rng = np.random.default_rng(seed=42)
    n_frames = MOCK_DEFAULT_N_FRAMES
    # A slow rise over time plus a residue offset, so the heatmap looks
    # roughly like a trajectory map.
    base = np.linspace(0, 3, n_frames)[None, :] + rng.normal(0, 0.3, size=(n_residues, n_frames))
    residue_offset = np.sin(np.linspace(0, 6, n_residues))[:, None]
    matrix = np.clip(base + residue_offset, 0, None)

    pd.DataFrame(matrix).to_csv(output_csv_path, index=False)

    return {"n_residues": n_residues, "n_frames": n_frames, "mocked": True}
