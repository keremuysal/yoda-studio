"""Shared pure-NumPy geometry primitives for Yoda Studio (Qt-free, VTK-free)."""
from .primitives import (  # noqa: F401
    _cached_fibonacci_sphere,
    _dihedral_deg,
    compute_angle,
    compute_dihedral,
    compute_distance,
    extract_backbone_segments,
    extract_coords,
    extract_vdw_radii,
    fibonacci_sphere,
)

__all__ = [
    "extract_coords",
    "extract_vdw_radii",
    "extract_backbone_segments",
    "fibonacci_sphere",
    "compute_distance",
    "compute_angle",
    "compute_dihedral",
]
