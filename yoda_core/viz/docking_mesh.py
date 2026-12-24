"""3D Ball & Stick PyVista mesh builder for molecular docking poses.

Isolated under ``yoda_core.viz`` so ``yoda_core.docking_io`` stays free of VTK / PyVista imports.
"""
from __future__ import annotations

import numpy as np
import pyvista as pv

from ..constants import ELEMENTS
from ..docking_io import DockingPose, find_pose_bonds
from ..meshing import bond_tubes, sphere_glyphs


def build_pose_stick_mesh(
    pose: DockingPose,
    color_rgb: tuple[float, float, float] | None = None,
    centroid: np.ndarray | None = None,
    thickness: float = 1.0,
) -> pv.PolyData | None:
    """Build a 3D Ball & Stick PyVista ``PolyData`` mesh for a ``DockingPose``."""
    atoms = pose.atoms
    if not atoms:
        return None
    bonds = pose.bonds if pose.bonds else find_pose_bonds(atoms, pose.branch_bonds)

    coords = np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)
    if centroid is not None:
        coords = coords - np.asarray(centroid, dtype=float)

    n = len(atoms)
    if color_rgb is not None:
        cols = np.tile(np.asarray(color_rgb, dtype=float), (n, 1))
    else:
        cols = np.array(
            [ELEMENTS.get(a.get('elem', 'C'), ELEMENTS['DEFAULT'])['color'] for a in atoms],
            dtype=float,
        )

    radii = np.array(
        [ELEMENTS.get(a.get('elem', 'C'), ELEMENTS['DEFAULT'])['stick_r'] for a in atoms],
        dtype=float,
    ) * 1.15 * float(thickness)

    parts = []
    sph = sphere_glyphs(coords, radii, cols)
    if sph is not None and sph.n_points > 0:
        parts.append(sph)

    if bonds:
        b_arr = np.asarray(bonds, dtype=int).reshape(-1, 2)
        valid_mask = (b_arr[:, 0] >= 0) & (b_arr[:, 0] < n) & (b_arr[:, 1] >= 0) & (b_arr[:, 1] < n)
        b_arr = b_arr[valid_mask]
        if len(b_arr) > 0:
            tubes = bond_tubes(
                coords[b_arr[:, 0]],
                coords[b_arr[:, 1]],
                cols[b_arr[:, 0]],
                cols[b_arr[:, 1]],
                radius=0.14 * float(thickness),
            )
            if tubes is not None and tubes.n_points > 0:
                parts.append(tubes)

    if not parts:
        return None
    for p in parts:
        p.cell_data.clear()
    merged = (
        parts[0]
        if len(parts) == 1
        else pv.merge(parts, merge_points=False).extract_surface(
            pass_pointid=False, pass_cellid=False, algorithm='dataset_surface'
        )
    )
    merged.cell_data.clear()
    try:
        merged.compute_normals(
            cell_normals=False, point_normals=True, inplace=True, auto_orient_normals=True
        )
    except Exception:
        pass
    return merged
