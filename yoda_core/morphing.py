"""Conformational Transition and Morphing Engine (Interpolation & Superposition).

Zero Qt imports for pure domain logic and headless unit testing.

Pipeline:
1. Rigid Superposition (Kabsch) via StructuralAligner to cancel global tumble/spin.
2. Atomic Matching & Filtering between Structure A and Structure B (all shared or backbone).
3. Trajectory Interpolation (Linear and Sinusoidal Ease-in / Ease-out).
4. Physical Relaxation: Bond length strain (>10%) and steric clash correction.
5. Multi-model PDB serialisation and Trajectory tensor generation.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .constants import AA3TO1, COVALENT_RADII
from .structure import PDBParser, format_pdb, parse_structure_text
from .structure_align import StructuralAligner, kabsch
from .trajectory import Trajectory


BACKBONE_ATOM_NAMES = frozenset({
    'N', 'CA', 'C', 'O', 'OXT',
    'P', 'OP1', 'OP2', "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"
})


@dataclass
class MorphResult:
    """Result of conformational interpolation containing trajectory and multi-model data."""
    trajectory: Trajectory
    coords: np.ndarray  # shape (K, N, 3)
    topology_atoms: list[dict[str, Any]]
    frames_atoms: list[list[dict[str, Any]]]
    n_frames: int
    n_atoms: int
    rmsd_endpoints: float
    method: str  # 'sinusoidal' | 'linear'
    loop_mode: str  # 'one_way' | 'bounce'
    relaxation_applied: bool = False
    matched_chain_a: str = ""
    matched_chain_b: str = ""

    def to_pdb_text(self) -> str:
        """Serialise all generated frames into a multi-model PDB string with MODEL/ENDMDL records."""
        flattened: list[dict[str, Any]] = []
        for model_atoms in self.frames_atoms:
            flattened.extend(model_atoms)
        return format_pdb(flattened)

    def save_pdb(self, filepath: str) -> None:
        """Write the multi-model trajectory PDB text to disk."""
        text = self.to_pdb_text()
        with open(filepath, 'w', encoding='utf-8') as f:
            f.write(text)


def _atom_key(a: dict[str, Any]) -> tuple[str, int, str, str]:
    """Produce normalized identity key (chain, resi, icode, name) for an atom."""
    chain = str(a.get('chain') or 'A').strip()
    try:
        resi = int(a.get('resi', 1))
    except (ValueError, TypeError):
        resi = 1
    icode = str(a.get('icode') or '').strip()
    name = str(a.get('name') or '').strip().upper()
    return (chain, resi, icode, name)


def match_structure_atoms(
    atoms_a: list[dict[str, Any]],
    atoms_b: list[dict[str, Any]],
    atom_filter: str = 'auto'
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Match and filter atoms between Structure A and Structure B.

    Args:
        atoms_a: Atom list of structure A (reference)
        atoms_b: Atom list of structure B (target)
        atom_filter: 'auto' | 'all' | 'backbone'

    Returns:
        (matched_a, matched_b): Two aligned lists of equal length.
    """
    first_model_a = atoms_a[0].get('model', 1) if atoms_a else 1
    first_model_b = atoms_b[0].get('model', 1) if atoms_b else 1

    a_filtered = [a for a in atoms_a if a.get('model', 1) == first_model_a]
    b_filtered = [b for b in atoms_b if b.get('model', 1) == first_model_b]

    # Map identity key -> atom
    map_b: dict[tuple[str, int, str, str], dict[str, Any]] = {}
    for b in b_filtered:
        k = _atom_key(b)
        if k not in map_b:
            map_b[k] = b

    matched_a: list[dict[str, Any]] = []
    matched_b: list[dict[str, Any]] = []

    # Filter according to mode
    for a in a_filtered:
        k = _atom_key(a)
        if atom_filter == 'backbone' and k[3] not in BACKBONE_ATOM_NAMES:
            continue
        if k in map_b:
            matched_a.append(a)
            matched_b.append(map_b[k])

    # If auto filter found very few matches (<3) but lengths match, check if 1-to-1 index matching works
    if atom_filter == 'auto' and len(matched_a) < 3:
        if len(a_filtered) == len(b_filtered) and len(a_filtered) >= 3:
            matched_a = list(a_filtered)
            matched_b = list(b_filtered)
        else:
            # Fallback to backbone-only matching
            matched_a.clear()
            matched_b.clear()
            for a in a_filtered:
                k = _atom_key(a)
                if k[3] in BACKBONE_ATOM_NAMES and k in map_b:
                    matched_a.append(a)
                    matched_b.append(map_b[k])

    if not matched_a:
        raise ValueError("Could not match any corresponding atoms between the two structures.")

    return matched_a, matched_b


def relax_frame_geometry(
    coords: np.ndarray,
    bonds: list[tuple[int, int]],
    ref_distances: np.ndarray,
    strain_threshold: float = 0.10,
    clash_cutoff: float = 1.20,
    max_iter: int = 5,
    relaxation_step: float = 0.50
) -> tuple[np.ndarray, bool]:
    """Apply local push-pull relaxation to bond deviations >10% and steric clashes.

    Args:
        coords: (N, 3) coordinates for the frame.
        bonds: List of (i, j) bonded atom index pairs.
        ref_distances: (len(bonds),) equilibrium bond distances.
        strain_threshold: Relative strain cutoff (0.10 = 10%).
        clash_cutoff: Steric distance cutoff in Angstroms.
        max_iter: Maximum relaxation iterations.
        relaxation_step: Damping/step factor alpha in [0, 1].

    Returns:
        (relaxed_coords, applied): Tuple of updated coordinates and boolean flag.
    """
    n_atoms = len(coords)
    if n_atoms < 2 or not bonds:
        return coords.copy(), False

    pts = coords.copy()
    bonds_arr = np.asarray(bonds, dtype=int)
    i_idx, j_idx = bonds_arr[:, 0], bonds_arr[:, 1]
    applied = False
    rng = np.random.default_rng(0)

    for _ in range(max(1, max_iter)):
        vec = pts[i_idx] - pts[j_idx]
        dist = np.linalg.norm(vec, axis=1)
        zero_mask = dist < 1e-6

        # Check bond strain: |d - d0| / d0 > threshold
        strain = np.abs(dist - ref_distances) / np.maximum(ref_distances, 1e-6)
        active_bonds = strain > strain_threshold

        if not active_bonds.any():
            break

        applied = True
        safe_dist = np.where(zero_mask, 1.0, dist)
        unit_vec = vec / safe_dist[:, None]
        if zero_mask.any():
            rand_vec = rng.normal(size=(int(zero_mask.sum()), 3))
            rand_norm = np.linalg.norm(rand_vec, axis=1, keepdims=True)
            degenerate = rand_norm[:, 0] < 1e-12
            if degenerate.any():
                rand_vec[degenerate] = np.array([1.0, 0.0, 0.0])
                rand_norm[degenerate] = 1.0
            unit_vec[zero_mask] = rand_vec / rand_norm
        delta = (dist - ref_distances) * active_bonds

        # Accumulate displacements per atom
        disp = np.zeros_like(pts)
        corr = 0.5 * relaxation_step * delta[:, None] * unit_vec
        np.add.at(disp, i_idx, -corr)
        np.add.at(disp, j_idx, corr)

        pts += disp

    # Steric clash resolution for extremely close non-bonded pairs (if any)
    if n_atoms > 2 and clash_cutoff > 0.0:
        # Check non-bonded pairs with KDTree or vectorized distance matrix if small
        if n_atoms <= 400:
            diff = pts[:, None, :] - pts[None, :, :]
            d2 = np.sum(diff ** 2, axis=-1)
            np.fill_diagonal(d2, 999.0)
            # Mask out bonded pairs
            d2[i_idx, j_idx] = 999.0
            d2[j_idx, i_idx] = 999.0
            clashes = np.where((d2 < clash_cutoff ** 2) & (d2 > 1e-8))
            if len(clashes[0]) > 0:
                applied = True
                u = clashes[0]
                v = clashes[1]
                c_dist = np.sqrt(d2[u, v])
                c_vec = (pts[u] - pts[v]) / c_dist[:, None]
                c_delta = 0.5 * (clash_cutoff - c_dist)[:, None] * c_vec
                np.add.at(pts, u, 0.25 * c_delta)
                np.add.at(pts, v, -0.25 * c_delta)

    return pts, applied


def interpolate_conformations(
    atoms_a: list[dict[str, Any]] | str,
    atoms_b: list[dict[str, Any]] | str,
    n_frames: int = 30,
    method: str = 'sinusoidal',
    loop_mode: str = 'one_way',
    pre_align: bool = True,
    atom_filter: str = 'auto',
    relax: bool = True,
    strain_threshold: float = 0.10,
    clash_cutoff: float = 1.20,
    max_relax_iter: int = 5
) -> MorphResult:
    """Generate smooth conformational morphing trajectory between two structures.

    Args:
        atoms_a: Reference structure A (list of atom dicts or PDB/mmCIF text)
        atoms_b: Target structure B (list of atom dicts or PDB/mmCIF text)
        n_frames: Number of intermediate frames from A to B (minimum 2, default 30)
        method: Interpolation pacing: 'sinusoidal' (Ease-in / Ease-out) or 'linear'
        loop_mode: Trajectory cycle: 'one_way' (A -> B) or 'bounce' (A -> B -> A)
        pre_align: If True, superposes Structure B onto A via Kabsch (default True)
        atom_filter: 'auto' | 'all' | 'backbone'
        relax: If True, performs bond relaxation when strain exceeds 10%
        strain_threshold: Bond deviation threshold for relaxation (default 0.10)
        clash_cutoff: Steric distance in Angstroms for clash repulsion (default 1.20)
        max_relax_iter: Max relaxation iterations per intermediate frame

    Returns:
        MorphResult object containing Trajectory, multi-model PDB writer, and metrics.
    """
    if n_frames < 2:
        raise ValueError(f"n_frames must be >= 2, got {n_frames}")

    # Parse input if strings
    if isinstance(atoms_a, str):
        parsed_a, _ = parse_structure_text(atoms_a)
    else:
        parsed_a = atoms_a

    if isinstance(atoms_b, str):
        parsed_b, _ = parse_structure_text(atoms_b)
    else:
        parsed_b = atoms_b

    if not parsed_a or not parsed_b:
        raise ValueError("Both structures must contain valid atoms.")

    matched_chain_a = ""
    matched_chain_b = ""

    # Optional Global Rigid Pre-alignment (Kabsch)
    working_b = parsed_b
    if pre_align:
        try:
            align_res = StructuralAligner.align_detailed(parsed_a, parsed_b)
            working_b = align_res.atoms_b
            matched_chain_a = align_res.chain_a
            matched_chain_b = align_res.chain_b
        except Exception:
            # Fallback will be handled directly after atom matching
            pass

    # Match corresponding atoms between A and B
    matched_a, matched_b = match_structure_atoms(parsed_a, working_b, atom_filter=atom_filter)
    n_atoms = len(matched_a)

    coords_a = np.array([[a['x'], a['y'], a['z']] for a in matched_a], dtype=np.float64)
    coords_b = np.array([[b['x'], b['y'], b['z']] for b in matched_b], dtype=np.float64)

    # If pre-alignment was requested but StructuralAligner couldn't find polymer CA chains,
    # align common atoms directly using Kabsch
    if pre_align and (not matched_chain_a) and n_atoms >= 3:
        R, t = kabsch(coords_b, coords_a)
        coords_b = coords_b @ R + t

    # Compute endpoint RMSD
    rmsd_endpoints = float(np.sqrt(np.mean(np.sum((coords_a - coords_b) ** 2, axis=1))))

    # Find reference covalent bonds for geometric relaxation
    ref_bonds: list[tuple[int, int]] = []
    ref_dist_list: list[float] = []
    if relax and n_atoms >= 2:
        # Try standard bond perception on matched A
        found_bonds = PDBParser.find_bonds(matched_a)
        if not found_bonds:
            # Check consecutive atoms in same chain
            for i in range(n_atoms - 1):
                a1, a2 = matched_a[i], matched_a[i + 1]
                if (a1.get('chain') == a2.get('chain') and
                        abs(int(a1.get('resi', 0)) - int(a2.get('resi', 0))) <= 1):
                    d_a = float(np.linalg.norm(coords_a[i] - coords_a[i + 1]))
                    if 0.5 < d_a < 4.2:
                        found_bonds.append((i, i + 1))

        ref_bonds = found_bonds
        if ref_bonds:
            b_arr = np.asarray(ref_bonds, dtype=int)
            d_a = np.linalg.norm(coords_a[b_arr[:, 0]] - coords_a[b_arr[:, 1]], axis=1)
            d_b = np.linalg.norm(coords_b[b_arr[:, 0]] - coords_b[b_arr[:, 1]], axis=1)
            # Use mean distance between A and B as target equilibrium bond length
            ref_dist_list = (0.5 * (d_a + d_b)).tolist()

    ref_distances = np.asarray(ref_dist_list, dtype=np.float64)

    # Generate forward intermediate frames from t = 0 to t = 1
    forward_frames: list[np.ndarray] = []
    any_relaxation = False

    for k in range(n_frames):
        t = k / (n_frames - 1)

        # Exact endpoints preserved for mathematical fidelity
        if k == 0:
            forward_frames.append(coords_a.copy())
            continue
        elif k == n_frames - 1:
            forward_frames.append(coords_b.copy())
            continue

        # Interpolation pacing
        if method in ('sinusoidal', 'ease_in_out'):
            # s(t) = 0.5 * (1 - cos(pi * t))
            s = 0.5 * (1.0 - math.cos(math.pi * t))
        else:
            s = t

        # Linear coordinate combination
        frame_xyz = (1.0 - s) * coords_a + s * coords_b

        # Apply relaxation if requested and bonds exist
        if relax and len(ref_bonds) > 0:
            frame_xyz, relaxed = relax_frame_geometry(
                frame_xyz,
                ref_bonds,
                ref_distances,
                strain_threshold=strain_threshold,
                clash_cutoff=clash_cutoff,
                max_iter=max_relax_iter
            )
            if relaxed:
                any_relaxation = True

        forward_frames.append(frame_xyz)

    # Handle loop mode: 'one_way' vs 'bounce'
    if loop_mode in ('bounce', 'loop', 'oscillate', 'pingpong'):
        # Oscillating cycle: A -> B -> A (avoids duplicating turnaround frames)
        all_frames = list(forward_frames)
        for k in range(n_frames - 2, 0, -1):
            all_frames.append(forward_frames[k].copy())
    else:
        all_frames = forward_frames

    total_k = len(all_frames)
    coords_tensor = np.zeros((total_k, n_atoms, 3), dtype=np.float32)
    frames_atoms: list[list[dict[str, Any]]] = []

    for k, f_xyz in enumerate(all_frames):
        coords_tensor[k] = f_xyz.astype(np.float32)
        model_atoms: list[dict[str, Any]] = []
        for i, a in enumerate(matched_a):
            atom_copy = dict(a)
            atom_copy['x'] = float(f_xyz[i, 0])
            atom_copy['y'] = float(f_xyz[i, 1])
            atom_copy['z'] = float(f_xyz[i, 2])
            atom_copy['model'] = k + 1
            model_atoms.append(atom_copy)
        frames_atoms.append(model_atoms)

    # Construct Trajectory object
    traj = Trajectory(
        coords=coords_tensor,
        topology_atoms=matched_a,
        label=f"Morph ({n_frames} frames, {method})",
        filename="morph_trajectory.pdb"
    )

    return MorphResult(
        trajectory=traj,
        coords=coords_tensor,
        topology_atoms=matched_a,
        frames_atoms=frames_atoms,
        n_frames=total_k,
        n_atoms=n_atoms,
        rmsd_endpoints=rmsd_endpoints,
        method=method,
        loop_mode=loop_mode,
        relaxation_applied=any_relaxation,
        matched_chain_a=matched_chain_a,
        matched_chain_b=matched_chain_b
    )
