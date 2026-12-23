"""Molecular Dynamics (MD) trajectory and NMR ensemble player data structures.

Fixed topology with 3D coordinate tensor:
    coords in R^(K x N x 3)
where K is the total number of frames/models and N is the total number of atoms.

Zero Qt imports for pure domain logic and headless unit testing.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .structure import parse_structure_text


def _kabsch_transform(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return optimal rigid transform ``(R, t)`` mapping ``mobile`` onto ``target``
    such that ``mobile @ R + t ~= target`` with ``det(R) = +1``.
    """
    m_pts = np.asarray(mobile, dtype=np.float64)
    t_pts = np.asarray(target, dtype=np.float64)
    c_m = m_pts.mean(axis=0)
    c_t = t_pts.mean(axis=0)
    if len(m_pts) <= 1:
        return np.eye(3, dtype=np.float64), c_t - c_m
    h = (m_pts - c_m).T @ (t_pts - c_t)
    u, _, vt = np.linalg.svd(h)
    d = -1.0 if np.linalg.det(u @ vt) < 0.0 else 1.0
    r = u @ np.diag([1.0, 1.0, d]) @ vt
    t = c_t - c_m @ r
    return r, t


def compute_frame_rmsd(
    coords: np.ndarray,
    ca_indices: np.ndarray | None = None,
    ref_frame: int = 0,
    align: bool = False,
) -> np.ndarray:
    """Vectorized calculation of RMSD of each frame relative to `ref_frame`.

    Args:
        coords: Tensor of shape (K, N, 3)
        ca_indices: Optional subset of atom indices (e.g. C-alpha) of shape (M,)
        ref_frame: 0-indexed reference frame (default: 0)
        align: If True, apply Kabsch optimal rigid-body superposition onto
            ``ref_frame`` before computing RMSD (default: False for backward
            compatibility with unaligned/translation-sensitive callers).

    Returns:
        Array of shape (K,) with RMSD values in Angstroms (np.float32).
    """
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros(0, dtype=np.float32)

    k_frames = coords.shape[0]
    if ref_frame < 0 or ref_frame >= k_frames:
        raise IndexError(f"ref_frame {ref_frame} out of range for {k_frames} frames")

    if ca_indices is not None and len(ca_indices) > 0:
        pts = coords[:, ca_indices, :]
    else:
        pts = coords

    m_atoms = pts.shape[1]
    if m_atoms == 0:
        return np.zeros(k_frames, dtype=np.float32)

    if align:
        if m_atoms == 1:
            return np.zeros(k_frames, dtype=np.float32)
        pts_d = np.asarray(pts, dtype=np.float64)
        pts_c = pts_d - np.mean(pts_d, axis=1, keepdims=True)
        ref_c = pts_c[ref_frame]
        norms_sq = np.einsum('kij,kij->k', pts_c, pts_c)
        ref_norm_sq = float(norms_sq[ref_frame])
        h_batch = np.einsum('kma,mb->kab', pts_c, ref_c)  # (K, 3, 3)
        s = np.linalg.svd(h_batch, compute_uv=False)      # (K, 3)
        sign = np.where(np.linalg.det(h_batch) < 0.0, -1.0, 1.0)
        msd = np.maximum(
            0.0,
            (norms_sq + ref_norm_sq - 2.0 * (s[:, 0] + s[:, 1] + sign * s[:, 2])) / m_atoms,
        )
        msd[ref_frame] = 0.0
        return np.sqrt(msd).astype(np.float32)

    ref = pts[ref_frame:ref_frame + 1, :, :]  # shape (1, M, 3)
    diff = pts - ref  # shape (K, M, 3)
    sq_dist = np.sum(diff ** 2, axis=-1)  # shape (K, M)
    mean_sq = np.mean(sq_dist, axis=-1)  # shape (K,)
    return np.sqrt(mean_sq).astype(np.float32)


def compute_pairwise_rmsd(
    coords: np.ndarray,
    ca_indices: np.ndarray | None = None,
    align: bool = False,
) -> np.ndarray:
    """Compute K x K pairwise RMSD matrix across all frames in O(K^2 + K*M) memory.

    Args:
        coords: Tensor of shape (K, N, 3)
        ca_indices: Optional subset of atom indices of shape (M,)
        align: If True, compute Kabsch-aligned pairwise RMSD via row-wise batched
            3x3 SVD. If False (default), compute unaligned RMSD via Gram matrix.
    """
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros((0, 0), dtype=np.float32)

    if ca_indices is not None and len(ca_indices) > 0:
        pts = coords[:, ca_indices, :]
    else:
        pts = coords

    k_frames, m_atoms, _ = pts.shape
    if m_atoms == 0 or k_frames == 1:
        return np.zeros((k_frames, k_frames), dtype=np.float32)

    if not align:
        # Gram matrix: ||a - b||^2 = ||a||^2 + ||b||^2 - 2 a.b in O(K^2) memory
        flat = np.asarray(pts, dtype=np.float64).reshape(k_frames, 3 * m_atoms)
        sq_norms = np.einsum('ij,ij->i', flat, flat)
        dist_sq = sq_norms[:, None] + sq_norms[None, :] - 2.0 * (flat @ flat.T)
        np.maximum(dist_sq, 0.0, out=dist_sq)
        np.fill_diagonal(dist_sq, 0.0)
        return np.sqrt(dist_sq / m_atoms).astype(np.float32)

    if m_atoms == 1:
        return np.zeros((k_frames, k_frames), dtype=np.float32)

    # Row-wise batched Kabsch SVD: O(K * 3 * 3) temporary memory per row
    pts_d = np.asarray(pts, dtype=np.float64)
    pts_c = pts_d - np.mean(pts_d, axis=1, keepdims=True)
    norms_sq = np.einsum('kij,kij->k', pts_c, pts_c)
    out = np.zeros((k_frames, k_frames), dtype=np.float32)

    for i in range(k_frames - 1):
        h_batch = np.einsum('ma,jmb->jab', pts_c[i], pts_c[i + 1:])  # (K-1-i, 3, 3)
        s = np.linalg.svd(h_batch, compute_uv=False)                 # (K-1-i, 3)
        sign = np.where(np.linalg.det(h_batch) < 0.0, -1.0, 1.0)
        msd = np.maximum(
            0.0,
            (norms_sq[i] + norms_sq[i + 1:] - 2.0 * (s[:, 0] + s[:, 1] + sign * s[:, 2])) / m_atoms,
        )
        row_rmsd = np.sqrt(msd).astype(np.float32)
        out[i, i + 1:] = row_rmsd
        out[i + 1:, i] = row_rmsd
    return out


def compute_radius_of_gyration(coords: np.ndarray) -> np.ndarray:
    """Compute radius of gyration (Rg) for each frame: shape (K,)."""
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros(0, dtype=np.float32)

    centroids = np.mean(coords, axis=1, keepdims=True)  # (K, 1, 3)
    diff = coords - centroids  # (K, N, 3)
    sq_dist = np.sum(diff ** 2, axis=-1)  # (K, N)
    return np.sqrt(np.mean(sq_dist, axis=-1)).astype(np.float32)


def compute_rmsf(
    coords: np.ndarray,
    align: bool = False,
    ca_indices: np.ndarray | None = None,
    ref_frame: int = 0,
) -> np.ndarray:
    """Compute per-atom Root Mean Square Fluctuation (RMSF) over all frames: shape (N,).

    Args:
        coords: Tensor of shape (K, N, 3)
        align: If True, Kabsch-align every frame onto ``ref_frame`` (using
            ``ca_indices`` if provided, else all atoms) before computing
            fluctuations around the mean position.
        ca_indices: Optional subset of atom indices used to fit the Kabsch
            alignment when ``align=True``.
        ref_frame: 0-indexed reference frame for Kabsch alignment (default: 0).
    """
    if coords.ndim != 3 or coords.shape[0] == 0:
        return np.zeros(0, dtype=np.float32)

    k_frames = coords.shape[0]
    if align:
        if ref_frame < 0 or ref_frame >= k_frames:
            raise IndexError(f"ref_frame {ref_frame} out of range for {k_frames} frames")
        coords_d = np.asarray(coords, dtype=np.float64)
        use_subset = ca_indices is not None and len(ca_indices) > 0
        ref_fit = coords_d[ref_frame, ca_indices, :] if use_subset else coords_d[ref_frame]
        aligned = np.empty_like(coords_d)
        aligned[ref_frame] = coords_d[ref_frame]
        for k in range(k_frames):
            if k == ref_frame:
                continue
            mob_fit = coords_d[k, ca_indices, :] if use_subset else coords_d[k]
            r, t = _kabsch_transform(mob_fit, ref_fit)
            aligned[k] = coords_d[k] @ r + t
        mean_pos = np.mean(aligned, axis=0, keepdims=True)
        diff = aligned - mean_pos
        sq_dist = np.sum(diff ** 2, axis=-1)
        return np.sqrt(np.mean(sq_dist, axis=0)).astype(np.float32)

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

    def compute_rmsd_to_frame(self, ref_frame: int, align: bool = False) -> np.ndarray:
        """Calculate RMSD series of all frames relative to specified reference frame."""
        return compute_frame_rmsd(self.coords, self.ca_indices, ref_frame=ref_frame, align=align)

    def compute_pairwise_rmsd(self, align: bool = False) -> np.ndarray:
        """Calculate K x K pairwise RMSD matrix across all frames."""
        return compute_pairwise_rmsd(self.coords, self.ca_indices, align=align)

    def compute_rmsf(self, align: bool = False, ref_frame: int = 0) -> np.ndarray:
        """Calculate per-atom Root Mean Square Fluctuation (RMSF)."""
        return compute_rmsf(
            self.coords,
            align=align,
            ca_indices=self.ca_indices if align else None,
            ref_frame=ref_frame,
        )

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
