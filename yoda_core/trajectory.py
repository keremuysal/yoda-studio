"""Molecular Dynamics (MD) trajectory and NMR ensemble player data structures.

Fixed topology with 3D coordinate tensor:
    coords in R^(K x N x 3)
where K is the total number of frames/models and N is the total number of atoms.

Zero Qt imports for pure domain logic and headless unit testing.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .structure import PDBParser, parse_structure_text


def compute_frame_rmsd(
    coords: np.ndarray,
    ca_indices: np.ndarray | None = None,
    ref_frame: int = 0
) -> np.ndarray:
    """Vectorized calculation of RMSD of each frame relative to `ref_frame`.

    Args:
        coords: Tensor of shape (K, N, 3)
        ca_indices: Optional subset of atom indices (e.g. C-alpha) of shape (M,)
        ref_frame: 0-indexed reference frame (default: 0)

    Returns:
        Array of shape (K,) with RMSD values in Angstroms (np.float32).
    """
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros(0, dtype=np.float32)

    if ca_indices is not None and len(ca_indices) > 0:
        pts = coords[:, ca_indices, :]
    else:
        pts = coords

    ref = pts[ref_frame:ref_frame + 1, :, :]  # shape (1, M, 3)
    diff = pts - ref  # shape (K, M, 3)
    sq_dist = np.sum(diff ** 2, axis=-1)  # shape (K, M)
    mean_sq = np.mean(sq_dist, axis=-1)  # shape (K,)
    return np.sqrt(mean_sq).astype(np.float32)


def compute_pairwise_rmsd(
    coords: np.ndarray,
    ca_indices: np.ndarray | None = None
) -> np.ndarray:
    """Compute K x K pairwise RMSD matrix across all frames."""
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros((0, 0), dtype=np.float32)

    if ca_indices is not None and len(ca_indices) > 0:
        pts = coords[:, ca_indices, :]
    else:
        pts = coords

    # pts: shape (K, M, 3)
    diff = pts[:, None, :, :] - pts[None, :, :, :]  # (K, K, M, 3)
    sq_dist = np.sum(diff ** 2, axis=-1)  # (K, K, M)
    return np.sqrt(np.mean(sq_dist, axis=-1)).astype(np.float32)


def compute_radius_of_gyration(coords: np.ndarray) -> np.ndarray:
    """Compute radius of gyration (Rg) for each frame: shape (K,)."""
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros(0, dtype=np.float32)

    centroids = np.mean(coords, axis=1, keepdims=True)  # (K, 1, 3)
    diff = coords - centroids  # (K, N, 3)
    sq_dist = np.sum(diff ** 2, axis=-1)  # (K, N)
    return np.sqrt(np.mean(sq_dist, axis=-1)).astype(np.float32)


def compute_rmsf(coords: np.ndarray) -> np.ndarray:
    """Compute per-atom Root Mean Square Fluctuation (RMSF) over all frames: shape (N,)."""
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros(0, dtype=np.float32)

    mean_pos = np.mean(coords, axis=0, keepdims=True)  # (1, N, 3)
    diff = coords - mean_pos  # (K, N, 3)
    sq_dist = np.sum(diff ** 2, axis=-1)  # (K, N)
    return np.sqrt(np.mean(sq_dist, axis=0)).astype(np.float32)


@dataclass
class Trajectory:
    """Trajectory or NMR Ensemble holding a 3D coordinate tensor X in R^(K x N x 3)."""
    coords: np.ndarray  # shape (K, N, 3)
    topology_atoms: list[dict[str, Any]]  # length N
    label: str = ""
    filename: str = ""
    ca_indices: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=int))
    rmsd_series: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.float32))
    rg_series: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.float32))

    def __post_init__(self):
        self.coords = np.asarray(self.coords, dtype=np.float32)
        if self.coords.ndim == 2:
            self.coords = self.coords[np.newaxis, :, :]  # promote (N, 3) to (1, N, 3)
        if self.coords.ndim != 3:
            raise ValueError(f"Trajectory coords must be 3D tensor (K, N, 3), got shape {self.coords.shape}")

        n_atoms = len(self.topology_atoms)
        if self.coords.shape[1] != n_atoms:
            raise ValueError(
                f"Coords atom count ({self.coords.shape[1]}) does not match topology atom count ({n_atoms})"
            )

        # C-alpha indices for RMSD calculation
        if len(self.ca_indices) == 0:
            ca_idx = [i for i, a in enumerate(self.topology_atoms) if a.get('is_ca')]
            if not ca_idx:
                poly_idx = [i for i, a in enumerate(self.topology_atoms) if a.get('category') == 'polymer']
                ca_idx = poly_idx if poly_idx else list(range(n_atoms))
            self.ca_indices = np.array(ca_idx, dtype=int)

        # Precalculate RMSD series and Rg series
        if len(self.rmsd_series) == 0:
            self.rmsd_series = compute_frame_rmsd(self.coords, self.ca_indices, ref_frame=0)
        if len(self.rg_series) == 0:
            self.rg_series = compute_radius_of_gyration(self.coords)

    @property
    def n_frames(self) -> int:
        return int(self.coords.shape[0])

    @property
    def n_atoms(self) -> int:
        return int(self.coords.shape[1])

    def get_frame_coords(self, frame_idx: int) -> np.ndarray:
        """Return (N, 3) array of atom coordinates for given frame."""
        idx = max(0, min(self.n_frames - 1, frame_idx))
        return self.coords[idx]

    def get_frame_atoms(self, frame_idx: int) -> list[dict[str, Any]]:
        """Return a copy of topology atoms with coordinates updated to given frame."""
        idx = max(0, min(self.n_frames - 1, frame_idx))
        frame_xyz = self.coords[idx]
        new_atoms = []
        for i, a in enumerate(self.topology_atoms):
            atom_copy = dict(a)
            atom_copy['x'] = float(frame_xyz[i, 0])
            atom_copy['y'] = float(frame_xyz[i, 1])
            atom_copy['z'] = float(frame_xyz[i, 2])
            atom_copy['model'] = idx + 1
            new_atoms.append(atom_copy)
        return new_atoms

    def get_rmsd(self, frame_idx: int) -> float:
        """Return RMSD of frame relative to frame 0 in Angstroms."""
        idx = max(0, min(self.n_frames - 1, frame_idx))
        if len(self.rmsd_series) > idx:
            return float(self.rmsd_series[idx])
        return 0.0

    def compute_rmsd_to_frame(self, ref_frame: int) -> np.ndarray:
        """Calculate RMSD series of all frames relative to specified reference frame."""
        return compute_frame_rmsd(self.coords, self.ca_indices, ref_frame=ref_frame)

    def compute_pairwise_rmsd(self) -> np.ndarray:
        """Calculate K x K pairwise RMSD matrix across all frames."""
        return compute_pairwise_rmsd(self.coords, self.ca_indices)

    def compute_rmsf(self) -> np.ndarray:
        """Calculate per-atom Root Mean Square Fluctuation (RMSF)."""
        return compute_rmsf(self.coords)

    def compute_rg(self) -> np.ndarray:
        """Calculate radius of gyration (Rg) across all frames."""
        return compute_radius_of_gyration(self.coords)

    @classmethod
    def from_models_list(
        cls,
        models: list[list[dict[str, Any]]],
        label: str = "",
        filename: str = ""
    ) -> Trajectory:
        """Construct Trajectory from a list of model atom lists."""
        if not models or not models[0]:
            raise ValueError("models list must contain at least one non-empty model")
        topology_atoms = models[0]
        n_atoms = len(topology_atoms)
        k_frames = len(models)
        coords = np.zeros((k_frames, n_atoms, 3), dtype=np.float32)
        for k, m in enumerate(models):
            for i, a in enumerate(m):
                if i < n_atoms:
                    coords[k, i] = [a.get('x', 0.0), a.get('y', 0.0), a.get('z', 0.0)]
        return cls(
            coords=coords,
            topology_atoms=topology_atoms,
            label=label,
            filename=filename
        )

    @classmethod
    def from_pdb_text(
        cls,
        pdb_text: str,
        base_atoms: list[dict[str, Any]] | None = None,
        label: str = "",
        filename: str = ""
    ) -> Trajectory:
        """Construct Trajectory from multi-model PDB text."""
        return cls.from_structure_text(
            pdb_text,
            filename_hint=filename or "structure.pdb",
            base_atoms=base_atoms,
            label=label
        )

    @classmethod
    def from_structure_text(
        cls,
        text: str,
        filename_hint: str = "",
        base_atoms: list[dict[str, Any]] | None = None,
        label: str = ""
    ) -> Trajectory:
        """Parse PDB or mmCIF multi-model text into a Trajectory coordinate tensor."""
        if base_atoms is None or len(base_atoms) == 0:
            base_atoms, _ = parse_structure_text(text, filename_hint=filename_hint, model=1)
        if not base_atoms:
            raise ValueError("No valid atoms found in structure text")

        n_atoms = len(base_atoms)

        # Fast path for standard PDB format with MODEL ... ENDMDL
        is_pdb = not (filename_hint.lower().endswith(('.cif', '.mmcif')) or text.lstrip().startswith('data_'))
        if is_pdb and "MODEL" in text:
            models_coords = []
            curr_coords = []
            in_model = False
            for line in text.splitlines():
                rec = line[:6].strip()
                if rec == 'MODEL':
                    in_model = True
                    if curr_coords:
                        models_coords.append(curr_coords)
                        curr_coords = []
                elif rec == 'ENDMDL':
                    if curr_coords:
                        models_coords.append(curr_coords)
                        curr_coords = []
                    in_model = False
                elif rec in ('ATOM', 'HETATM') and len(line) >= 54:
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        curr_coords.append([x, y, z])
                    except ValueError:
                        pass
            if curr_coords:
                models_coords.append(curr_coords)

            # Check if fast extraction matches topology atom count
            if models_coords and all(len(mc) == n_atoms for mc in models_coords):
                coords = np.array(models_coords, dtype=np.float32)
                return cls(
                    coords=coords,
                    topology_atoms=base_atoms,
                    label=label or filename_hint,
                    filename=filename_hint
                )

        # General / mmCIF path using parse_structure_text(model='all')
        atoms_all, rep = parse_structure_text(text, filename_hint=filename_hint, model='all')
        if not atoms_all:
            # Single frame fallback with base_atoms
            xyz = np.array([[a['x'], a['y'], a['z']] for a in base_atoms], dtype=np.float32)
            coords = xyz[np.newaxis, :, :]
            return cls(
                coords=coords,
                topology_atoms=base_atoms,
                label=label or filename_hint,
                filename=filename_hint
            )

        # Group atoms by model
        by_model: dict[int, list[dict[str, Any]]] = {}
        for a in atoms_all:
            by_model.setdefault(a.get('model', 1), []).append(a)

        sorted_models = sorted(by_model.keys())
        k_frames = len(sorted_models)
        coords = np.zeros((k_frames, n_atoms, 3), dtype=np.float32)

        # Match each model to base_atoms
        for k, mnum in enumerate(sorted_models):
            m_atoms = by_model[mnum]
            if len(m_atoms) == n_atoms:
                coords[k] = np.array([[a['x'], a['y'], a['z']] for a in m_atoms], dtype=np.float32)
            else:
                # Map by identity key
                key_map = {(a['chain'], a['resi'], a.get('icode', ''), a['name']): (a['x'], a['y'], a['z'])
                           for a in m_atoms}
                for i, ba in enumerate(base_atoms):
                    b_key = (ba['chain'], ba['resi'], ba.get('icode', ''), ba['name'])
                    if b_key in key_map:
                        coords[k, i] = key_map[b_key]
                    else:
                        coords[k, i] = [ba['x'], ba['y'], ba['z']]

        return cls(
            coords=coords,
            topology_atoms=base_atoms,
            label=label or filename_hint,
            filename=filename_hint
        )
