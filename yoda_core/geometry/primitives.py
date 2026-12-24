"""Shared coordinate, radius, backbone-chain, Fibonacci-sphere, and angle/distance primitives.

Pure Python / NumPy (Qt-free, VTK-free).
"""
from __future__ import annotations

from functools import lru_cache
import numpy as np

from ..constants import ELEMENTS


def extract_coords(atoms: list[dict], dtype=float) -> np.ndarray:
    """Extract an ``(N, 3)`` NumPy array of Cartesian coordinates from atom dicts."""
    if not atoms:
        return np.empty((0, 3), dtype=dtype)
    return np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=dtype)


def extract_vdw_radii(atoms: list[dict], dtype=float) -> np.ndarray:
    """Extract an ``(N,)`` array of van der Waals radii from atom dicts."""
    if not atoms:
        return np.empty((0,), dtype=dtype)
    default_r = ELEMENTS['DEFAULT']['vdw']
    return np.array(
        [ELEMENTS.get((a.get('elem') or 'DEFAULT').upper(), ELEMENTS['DEFAULT']).get('vdw', default_r) for a in atoms],
        dtype=dtype,
    )


def extract_backbone_segments(atoms: list[dict], active: list[int] | None = None):
    """Yield ``(indices_into_atoms, is_nucleic)`` continuous backbone polylines.

    Proteins use ``CA`` atoms (gap cutoff 4.5 Å); nucleic acids use ``C4'`` atoms
    (gap cutoff 8.5 Å). Segments split at chain/model boundaries and gaps.
    """
    indices = range(len(atoms)) if active is None else active
    reps: dict[tuple, list[int]] = {}
    seen = set()
    for i in indices:
        a = atoms[i]
        if a.get('category') != 'polymer':
            continue
        nuc = bool(a.get('is_nucleic', False))
        if not ((a.get('name') == "C4'") if nuc else a.get('is_ca', False)):
            continue
        key = (a.get('model', 1), a.get('chain'), a.get('resi'), a.get('icode', ''))
        if key in seen:
            continue
        seen.add(key)
        reps.setdefault((a.get('model', 1), a.get('chain'), nuc), []).append(i)

    for (_, _, nuc), idxs in reps.items():
        limit = 8.5 if nuc else 4.5
        xyz = np.array([[atoms[i]['x'], atoms[i]['y'], atoms[i]['z']] for i in idxs], dtype=float)
        brk = (
            np.r_[False, np.linalg.norm(np.diff(xyz, axis=0), axis=1) > limit]
            if len(idxs) > 1
            else np.array([False])
        )
        start = 0
        for k in range(1, len(idxs) + 1):
            if k == len(idxs) or brk[k]:
                yield idxs[start:k], nuc
                start = k


@lru_cache(maxsize=16)
def _cached_fibonacci_sphere(n_points: int) -> np.ndarray:
    """Internal cached builder for unit-sphere Fibonacci lattice points."""
    if n_points <= 0:
        raise ValueError("n_points must be a positive integer")
    idx = np.arange(n_points, dtype=np.float64)
    golden_angle = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - 2.0 * (idx + 0.5) / float(n_points)
    radius = np.sqrt(np.clip(1.0 - y * y, 0.0, 1.0))
    theta = golden_angle * idx
    x = radius * np.cos(theta)
    z = radius * np.sin(theta)
    pts = np.column_stack((x, y, z))
    pts.setflags(write=False)
    return pts


def fibonacci_sphere(n_points: int = 92) -> np.ndarray:
    """Return ``(n_points, 3)`` uniformly distributed unit vectors on the unit sphere."""
    return _cached_fibonacci_sphere(int(n_points)).copy()


def _dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    """Compute IUPAC torsion angle (in degrees, [-180, 180]) for 4 3D points."""
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    norm_b1 = np.linalg.norm(b1)
    if norm_b1 < 1e-8:
        return 0.0
    b1_u = b1 / norm_b1
    v = b0 - np.dot(b0, b1_u) * b1_u
    w = b2 - np.dot(b2, b1_u) * b1_u
    if np.linalg.norm(v) < 1e-8 or np.linalg.norm(w) < 1e-8:
        return 0.0
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(v, b1_u), w))
    return float(np.degrees(np.arctan2(y, x)))


def compute_distance(p1, p2) -> float:
    """Euclidean distance between two atoms or 3D points in Angstroms."""
    xyz1 = np.array([p1['x'], p1['y'], p1['z']] if isinstance(p1, dict) else p1, dtype=float)
    xyz2 = np.array([p2['x'], p2['y'], p2['z']] if isinstance(p2, dict) else p2, dtype=float)
    return float(np.linalg.norm(xyz1 - xyz2))


def compute_angle(p1, p2, p3) -> float:
    """Angle in degrees at vertex p2 formed by vectors (p1 - p2) and (p3 - p2)."""
    xyz1 = np.array([p1['x'], p1['y'], p1['z']] if isinstance(p1, dict) else p1, dtype=float)
    xyz2 = np.array([p2['x'], p2['y'], p2['z']] if isinstance(p2, dict) else p2, dtype=float)
    xyz3 = np.array([p3['x'], p3['y'], p3['z']] if isinstance(p3, dict) else p3, dtype=float)
    v1 = xyz1 - xyz2
    v2 = xyz3 - xyz2
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 < 1e-8 or n2 < 1e-8:
        return 0.0
    cosine = float(np.dot(v1, v2) / (n1 * n2))
    cosine = np.clip(cosine, -1.0, 1.0)
    return float(np.degrees(np.arccos(cosine)))


def compute_dihedral(p0, p1, p2, p3) -> float:
    """IUPAC dihedral torsion angle in degrees [-180, 180] for 4 atoms / points."""
    xyz0 = np.array([p0['x'], p0['y'], p0['z']] if isinstance(p0, dict) else p0, dtype=float)
    xyz1 = np.array([p1['x'], p1['y'], p1['z']] if isinstance(p1, dict) else p1, dtype=float)
    xyz2 = np.array([p2['x'], p2['y'], p2['z']] if isinstance(p2, dict) else p2, dtype=float)
    xyz3 = np.array([p3['x'], p3['y'], p3['z']] if isinstance(p3, dict) else p3, dtype=float)
    return _dihedral_deg(xyz0, xyz1, xyz2, xyz3)
