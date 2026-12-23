"""2D Ligand Interaction Diagram (PoseView / IUPAC style) engine for Yoda Studio.

Pure Python / NumPy implementation (100% Qt-free).
Provides:
1. 3D-to-2D ligand coordinate projection via Principal Component Analysis (PCA)
   with spring-force (force-directed) steric clash & ring preservation refinement.
2. Radial placement of surrounding binding-pocket amino acids (<= 4.0 A) with
   angular collision avoidance.
3. Detection and IUPAC / PoseView symbology for:
   - Hydrogen bonds (donor -> acceptor blue dashed lines with distance labels),
   - Salt bridges (red/blue anionic/cationic charge circles and double lines),
   - Hydrophobic contacts (residue sunburst arcs / spoke eyelashes facing ligand),
   - pi-pi stacking (parallel purple dashed lines between aromatic rings),
   - Solvent exposure (blue halo contour on solvent-exposed ligand atoms).
4. Pure W3C SVG vector output generation without external cheminformatics dependencies.
"""

from __future__ import annotations

import html as _html
import math
from typing import Any

import numpy as np
from scipy.spatial import cKDTree

from .constants import (
    AA3TO1,
    COVALENT_RADII,
    ELEMENTS,
    INORGANIC_RESIDUES,
    NON_BONDING_ELEMENTS,
    NUCLEIC_RESIDUES,
    WATER_RESIDUES,
)

# ---------------------------------------------------------------------------
# Chemical & Residue Classification Tables for 2D Interaction Diagrams
# ---------------------------------------------------------------------------
AROMATIC_RESIDUES = {"PHE", "TYR", "TRP", "HIS", "HID", "HIE", "HIP"}

PROTEIN_RING_ATOMS = {
    "PHE": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TYR": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TRP": ("CG", "CD1", "NE1", "CE2", "CD2", "CE3", "CZ3", "CH2", "CZ2"),
    "HIS": ("CG", "ND1", "CE1", "NE2", "CD2"),
    "HID": ("CG", "ND1", "CE1", "NE2", "CD2"),
    "HIE": ("CG", "ND1", "CE1", "NE2", "CD2"),
    "HIP": ("CG", "ND1", "CE1", "NE2", "CD2"),
}

ACIDIC_RESIDUE_ATOMS = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}

BASIC_RESIDUE_ATOMS = {
    "LYS": {"NZ"},
    "ARG": {"NE", "NH1", "NH2"},
    "HIS": {"ND1", "NE2"},
    "HIP": {"ND1", "NE2"},
}

# Protein atoms that act purely as H-bond donors
PROTEIN_DONOR_ATOMS = {
    ("ANY", "N"),
    ("LYS", "NZ"),
    ("ARG", "NE"),
    ("ARG", "NH1"),
    ("ARG", "NH2"),
    ("TRP", "NE1"),
    ("ASN", "ND2"),
    ("GLN", "NE2"),
}

# Protein atoms that act purely as H-bond acceptors
PROTEIN_ACCEPTOR_ATOMS = {
    ("ANY", "O"),
    ("ANY", "OXT"),
    ("ASP", "OD1"),
    ("ASP", "OD2"),
    ("GLU", "OE1"),
    ("GLU", "OE2"),
    ("ASN", "OD1"),
    ("GLN", "OE1"),
}

# Ambilabile protein polar atoms (both donor and acceptor)
PROTEIN_AMBILABILE_ATOMS = {
    ("SER", "OG"),
    ("THR", "OG1"),
    ("TYR", "OH"),
    ("HIS", "ND1"),
    ("HIS", "NE2"),
    ("HID", "ND1"),
    ("HID", "NE2"),
    ("HIE", "ND1"),
    ("HIE", "NE2"),
    ("HIP", "ND1"),
    ("HIP", "NE2"),
    ("CYS", "SG"),
}

HYDROPHOBIC_RESIDUES = {
    "ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO", "CYS", "CYX", "MSE", "TYR"
}

# Element colours for 2D chemical drawing (high-contrast publication palette)
ELEMENT_2D_COLORS = {
    "C": "#334155",
    "N": "#2563eb",
    "O": "#dc2626",
    "S": "#ca8a04",
    "P": "#ea580c",
    "F": "#16a34a",
    "CL": "#15803d",
    "BR": "#991b1b",
    "I": "#7e22ce",
    "FE": "#c2410c",
    "ZN": "#475569",
    "MG": "#15803d",
    "CA": "#16a34a",
    "MN": "#6d28d9",
    "CU": "#b45309",
    "SE": "#d97706",
}


# ---------------------------------------------------------------------------
# Internal Helpers
# ---------------------------------------------------------------------------
def _ensure_atom_categories(atoms: list[dict]) -> list[dict]:
    """Return atom dicts with guaranteed 'category', 'elem', 'model', 'chain', 'resi' fields."""
    if not atoms:
        return []
    need_copy = any("category" not in a or not a.get("elem") for a in atoms)
    if not need_copy:
        return atoms

    out = []
    groups: dict[tuple, list[dict]] = {}
    for idx, raw in enumerate(atoms):
        a = dict(raw)
        a.setdefault("model", 1)
        a.setdefault("chain", "A")
        a.setdefault("resi", 1)
        a.setdefault("icode", "")
        a.setdefault("name", f"C{idx + 1}")
        rname = str(a.get("res_name", "LIG")).strip().upper()
        a["res_name"] = rname
        is_het = bool(a.get("is_het", rname not in AA3TO1 and rname not in NUCLEIC_RESIDUES))
        if "elem" not in a or not a["elem"]:
            nm = "".join(ch for ch in a["name"].upper() if ch.isalpha())
            if is_het and nm[:2] in ("CL", "BR", "FE", "ZN", "MG", "MN", "CU", "SE"):
                a["elem"] = nm[:2]
            elif is_het and nm[:2] == "CA" and rname in ("CA", "CAL", "CA2", "CA2+", "CA+2"):
                a["elem"] = "CA"
            else:
                a["elem"] = nm[:1] or "C"
        else:
            a["elem"] = str(a["elem"]).strip().upper()

        if "category" not in a:
            a["is_het"] = is_het
            if rname in WATER_RESIDUES:
                a["category"] = "solvent"
            elif not is_het or rname in AA3TO1 or rname in NUCLEIC_RESIDUES:
                a["category"] = "polymer"
            else:
                key = (a["model"], a["chain"], a["resi"], a["icode"], rname)
                groups.setdefault(key, []).append(a)
        out.append(a)

    for key, members in groups.items():
        has_c = any(m["elem"] == "C" for m in members)
        rname = key[4]
        inorg = (rname in INORGANIC_RESIDUES) or (not has_c and len(members) <= 6)
        cat = "inorganic" if inorg else "organic"
        for m in members:
            m["category"] = cat
    return out


def _perceive_ligand_bonds(ligand_atoms: list[dict], tolerance: float = 0.45) -> list[tuple[int, int]]:
    """Perceive covalent bonds within ``ligand_atoms`` (local indices 0..N-1)."""
    n = len(ligand_atoms)
    if n < 2:
        return []
    coords = np.array([[float(a["x"]), float(a["y"]), float(a["z"])] for a in ligand_atoms], dtype=float)
    radii = np.array([COVALENT_RADII.get(str(a.get("elem", "C")).upper(), 0.76) for a in ligand_atoms], dtype=float)
    elems = [str(a.get("elem", "C")).upper() for a in ligand_atoms]

    bonds: list[tuple[int, int]] = []
    for i in range(n):
        if elems[i] in NON_BONDING_ELEMENTS:
            continue
        for j in range(i + 1, n):
            if elems[j] in NON_BONDING_ELEMENTS:
                continue
            if elems[i] == "H" and elems[j] == "H":
                continue
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if 0.4 < d <= (radii[i] + radii[j] + tolerance):
                bonds.append((i, j))
    return bonds


def list_structure_ligands(atoms: list[dict], include_inorganic: bool = True) -> list[dict]:
    """Return a list of ligands in the active model, sorted with organic ligands first."""
    atoms = _ensure_atom_categories(atoms)
    if not atoms:
        return []
    first_model = atoms[0].get("model", 1)
    groups: dict[tuple, list[tuple[int, dict]]] = {}
    allowed_cats = ("organic", "inorganic") if include_inorganic else ("organic",)
    for idx, a in enumerate(atoms):
        if a.get("model", 1) != first_model:
            continue
        cat = a.get("category", "polymer")
        if cat in allowed_cats:
            key = (
                str(a.get("chain") or "A"),
                int(a.get("resi", 0)),
                str(a.get("icode", "") or ""),
                str(a.get("res_name", "LIG")).upper(),
                cat,
            )
            groups.setdefault(key, []).append((idx, a))

    result = []
    for (ch, resi, icode, rname, cat), pairs in groups.items():
        heavy = [a for _, a in pairs if str(a.get("elem", "C")).upper() != "H"]
        used_pairs = [(i, a) for i, a in pairs if str(a.get("elem", "C")).upper() != "H"] or pairs
        result.append({
            "chain": ch,
            "resi": resi,
            "icode": icode,
            "res_name": rname,
            "category": cat,
            "n_atoms": len(used_pairs),
            "n_heavy": len(heavy),
            "atom_indices": [i for i, _ in used_pairs],
            "atoms": [a for _, a in used_pairs],
            "label": f"{rname} (Chain {ch} #{resi}{icode})",
        })

    # Sort organic before inorganic, larger ligands first, then by chain/resi
    result.sort(key=lambda d: (0 if d["category"] == "organic" else 1, -d["n_heavy"], d["chain"], d["resi"]))
    return result


# ---------------------------------------------------------------------------
# 1. Ligand 2D Projection (PCA + Force-Directed Spring Layout)
# ---------------------------------------------------------------------------
def _compute_pca_projection(coords_3d: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute centered 2D PCA projection with deterministic sign convention on both coords and axes."""
    centered = coords_3d - coords_3d.mean(axis=0, keepdims=True)
    _, s_vals, vt = np.linalg.svd(centered, full_matrices=False)
    axes = vt[:2].T.copy()  # (3, 2)
    coords_2d = centered @ axes  # (N, 2)

    # Deterministic sign convention (orthogonal reflection preserves all distances)
    farthest_idx = int(np.argmax(np.linalg.norm(coords_2d, axis=1)))
    if coords_2d[farthest_idx, 0] < 0:
        axes[:, 0] *= -1.0
        coords_2d[:, 0] *= -1.0
    second_idx = int(np.argmax(np.abs(coords_2d[:, 1])))
    if coords_2d[second_idx, 1] < 0:
        axes[:, 1] *= -1.0
        coords_2d[:, 1] *= -1.0
    return coords_2d, axes, s_vals


def project_ligand_2d(
    ligand_atoms: list[dict] | np.ndarray,
    bonds: list[tuple[int, int]] | None = None,
    optimize: bool = True,
    max_iter: int = 120,
    return_axes: bool = False,
) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    """Project 3D ligand atom coordinates onto a 2D plane (x', y') in Angstroms.

    Algorithm:
    1. Principal Component Analysis (PCA / SVD) onto the top two variance axes.
       For planar structures (such as a benzene ring at any 3D orientation),
       PCA projection is an exact isometry and preserves all pairwise distances.
    2. Spring-force (force-directed) optimization for non-planar 3D conformers:
       preserves covalent bond lengths and 1-3 / 1-4 ring angles while resolving
       2D steric overlaps between non-bonded atoms.

    Parameters
    ----------
    ligand_atoms : list[dict] or np.ndarray of shape (N, 3)
        3D ligand atoms or coordinate array.
    bonds : list[tuple[int, int]] or None
        Local covalent bond index pairs (perceived automatically if None).
    optimize : bool
        Whether to run force-directed spring relaxation when non-planar / clashing.
    max_iter : int
        Maximum iterations for force-directed refinement.

    Returns
    -------
    coords_2d : np.ndarray of shape (N, 2)
        Centered 2D coordinates in Angstroms.
    """
    if isinstance(ligand_atoms, np.ndarray):
        coords_3d = np.asarray(ligand_atoms, dtype=float)
        if coords_3d.ndim != 2 or coords_3d.shape[1] != 3:
            raise ValueError("Coordinate array must have shape (N, 3)")
        atom_dicts = [
            {"x": float(c[0]), "y": float(c[1]), "z": float(c[2]), "elem": "C"}
            for c in coords_3d
        ]
    else:
        atom_dicts = list(ligand_atoms)
        if not atom_dicts:
            empty = np.zeros((0, 2), dtype=float)
            return (empty, np.eye(3, 2, dtype=float)) if return_axes else empty
        if isinstance(atom_dicts[0], (list, tuple, np.ndarray)):
            coords_3d = np.asarray(atom_dicts, dtype=float)
            atom_dicts = [
                {"x": float(c[0]), "y": float(c[1]), "z": float(c[2]), "elem": "C"}
                for c in coords_3d
            ]
        else:
            coords_3d = np.array(
                [[float(a["x"]), float(a["y"]), float(a["z"])] for a in atom_dicts],
                dtype=float,
            )

    n = len(coords_3d)
    if n == 0:
        empty = np.zeros((0, 2), dtype=float)
        return (empty, np.eye(3, 2, dtype=float)) if return_axes else empty
    if n == 1:
        single = np.zeros((1, 2), dtype=float)
        return (single, np.eye(3, 2, dtype=float)) if return_axes else single
    if n == 2:
        diff_vec = coords_3d[1] - coords_3d[0]
        d = float(np.linalg.norm(diff_vec))
        pair_2d = np.array([[-0.5 * d, 0.0], [0.5 * d, 0.0]], dtype=float)
        if return_axes:
            axes_2 = np.eye(3, 2, dtype=float)
            if d > 1e-8:
                u = diff_vec / d
                ref = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                v = np.cross(u, ref)
                v = v / float(np.linalg.norm(v))
                axes_2 = np.column_stack((u, v))
            return pair_2d, axes_2
        return pair_2d

    # Step 1: Center & PCA projection onto top 2 principal axes via SVD
    coords_2d, axes, s_vals = _compute_pca_projection(coords_3d)

    if not optimize:
        out_2d = coords_2d - coords_2d.mean(axis=0, keepdims=True)
        return (out_2d, axes) if return_axes else out_2d

    # Check if the 3D structure is already planar (sigma_3 ~ 0)
    out_of_plane_sigma = float(s_vals[2]) if len(s_vals) >= 3 else 0.0
    diff_3d = coords_3d[:, None, :] - coords_3d[None, :, :]
    dist_3d = np.linalg.norm(diff_3d, axis=-1)
    diff_2d = coords_2d[:, None, :] - coords_2d[None, :, :]
    dist_2d = np.linalg.norm(diff_2d, axis=-1)

    if bonds is None:
        bonds = _perceive_ligand_bonds(atom_dicts)

    # If already planar and no steric overlap in 2D, PCA is already optimal
    off_diag = ~np.eye(n, dtype=bool)
    min_nonzero_2d = float(np.min(dist_2d[off_diag])) if np.any(off_diag) else 99.0
    if out_of_plane_sigma < 1e-2 and min_nonzero_2d >= 0.95:
        out_2d = coords_2d - coords_2d.mean(axis=0, keepdims=True)
        return (out_2d, axes) if return_axes else out_2d

    # Step 2: Force-directed spring refinement for non-planar 3D conformers
    adj: dict[int, set[int]] = {i: set() for i in range(n)}
    for u, v in bonds:
        if 0 <= u < n and 0 <= v < n and u != v:
            adj[u].add(v)
            adj[v].add(u)

    # Collect 1-2 (bonded), 1-3 (angle), and 1-4 (ring/torsion) distance springs
    spring_pairs: list[tuple[int, int, float, float]] = []
    seen_pairs: set[tuple[int, int]] = set()

    for u, v in bonds:
        if 0 <= u < n and 0 <= v < n and u != v:
            pair = (min(u, v), max(u, v))
            if pair not in seen_pairs:
                seen_pairs.add(pair)
                target = max(1.15, float(dist_3d[u, v]))
                spring_pairs.append((pair[0], pair[1], target, 1.0))

    # 1-3 geminal pairs (preserve bond angles and ring shapes)
    for mid in range(n):
        nbrs = sorted(adj[mid])
        for i_idx in range(len(nbrs)):
            for j_idx in range(i_idx + 1, len(nbrs)):
                u, v = nbrs[i_idx], nbrs[j_idx]
                pair = (min(u, v), max(u, v))
                if pair not in seen_pairs:
                    seen_pairs.add(pair)
                    target = max(1.9, float(dist_3d[u, v]))
                    spring_pairs.append((pair[0], pair[1], target, 0.50))

    # 1-4 ring pairs (keep 6-membered rings regular hexagons)
    rings = detect_aromatic_rings(atom_dicts, bonds, require_planar=False)
    for ring in rings:
        r_idx = ring["indices"]
        k_len = len(r_idx)
        for a_i in range(k_len):
            for b_i in range(a_i + 1, k_len):
                u, v = r_idx[a_i], r_idx[b_i]
                pair = (min(u, v), max(u, v))
                if pair not in seen_pairs:
                    seen_pairs.add(pair)
                    target = max(2.2, float(dist_3d[u, v]))
                    spring_pairs.append((pair[0], pair[1], target, 0.45))

    pos = coords_2d.copy()
    clash_dist = 1.15

    for it in range(max_iter):
        forces = np.zeros_like(pos)
        step_scale = 0.18 * (1.0 - 0.65 * (it / max(1, max_iter)))

        # Harmonic spring forces for 1-2, 1-3, and ring pairs
        for u, v, target_d, k_spring in spring_pairs:
            delta = pos[v] - pos[u]
            d = float(np.linalg.norm(delta))
            if d < 1e-6:
                direction = np.array([1.0, 0.0], dtype=float)
            else:
                direction = delta / d
            err = d - target_d
            f_vec = k_spring * err * direction
            forces[u] += f_vec
            forces[v] -= f_vec

        # Steric repulsion between non-bonded close atoms in 2D
        for i in range(n):
            for j in range(i + 1, n):
                if (i, j) in seen_pairs:
                    continue
                delta = pos[j] - pos[i]
                d = float(np.linalg.norm(delta))
                if d < clash_dist:
                    if d < 1e-5:
                        angle = 2.0 * math.pi * ((i * 7 + j * 13) % 19) / 19.0
                        direction = np.array([math.cos(angle), math.sin(angle)], dtype=float)
                    else:
                        direction = delta / d
                    rep = 0.65 * (clash_dist - d) * direction
                    forces[i] -= rep
                    forces[j] += rep

        max_f = float(np.max(np.linalg.norm(forces, axis=1)))
        if max_f < 1e-4:
            break
        disp = np.clip(forces * step_scale, -0.25, 0.25)
        pos += disp

    pos -= pos.mean(axis=0, keepdims=True)
    return (pos, axes) if return_axes else pos


# ---------------------------------------------------------------------------
# Ring Perception (5- and 6-membered rings for pi-pi stacking & 2D drawing)
# ---------------------------------------------------------------------------
def detect_aromatic_rings(
    atoms: list[dict],
    bonds: list[tuple[int, int]] | None = None,
    require_planar: bool = True,
) -> list[dict]:
    """Find 5- and 6-membered rings in ``atoms`` and compute their 3D center and normal."""
    n = len(atoms)
    if n < 5:
        return []
    if bonds is None:
        bonds = _perceive_ligand_bonds(atoms)

    adj: dict[int, list[int]] = {i: [] for i in range(n)}
    for u, v in bonds:
        if 0 <= u < n and 0 <= v < n and u != v:
            if str(atoms[u].get("elem", "C")).upper() == "H":
                continue
            if str(atoms[v].get("elem", "C")).upper() == "H":
                continue
            adj[u].append(v)
            adj[v].append(u)

    found_sets: list[frozenset[int]] = []
    ordered_cycles: list[list[int]] = []

    def _dfs(start: int, current: int, path: list[int]):
        if len(path) > 6:
            return
        for nxt in adj[current]:
            if nxt == start and len(path) in (5, 6):
                fset = frozenset(path)
                if fset not in found_sets:
                    # Check chordless (no internal shortcut across the cycle)
                    chords = 0
                    for idx_a in range(len(path)):
                        for idx_b in range(idx_a + 2, len(path)):
                            if idx_a == 0 and idx_b == len(path) - 1:
                                continue
                            if path[idx_b] in adj[path[idx_a]]:
                                chords += 1
                    if chords == 0:
                        found_sets.append(fset)
                        ordered_cycles.append(list(path))
            elif nxt > start and nxt not in path and len(path) < 6:
                _dfs(start, nxt, path + [nxt])

    for s in range(n):
        _dfs(s, s, [s])

    rings = []
    for cyc in ordered_cycles:
        pts = np.array([[float(atoms[i]["x"]), float(atoms[i]["y"]), float(atoms[i]["z"])] for i in cyc], dtype=float)
        center = pts.mean(axis=0)
        centered = pts - center
        _, s_vals, vt = np.linalg.svd(centered, full_matrices=False)
        rmsd_plane = float(s_vals[2]) / math.sqrt(len(cyc)) if len(s_vals) >= 3 else 0.0
        normal = vt[2] if len(vt) >= 3 else np.array([0.0, 0.0, 1.0], dtype=float)
        norm_len = float(np.linalg.norm(normal))
        if norm_len > 1e-8:
            normal = normal / norm_len
        is_planar = rmsd_plane <= 0.18
        if require_planar and not is_planar:
            continue
        rings.append({
            "indices": cyc,
            "size": len(cyc),
            "center_3d": center,
            "normal_3d": normal,
            "is_aromatic": is_planar,
            "rmsd_plane": round(rmsd_plane, 4),
        })
    return rings


def _extract_protein_aromatic_ring(res_atoms: list[dict], res_name: str) -> dict | None:
    """Return 3D ring center and normal for an aromatic protein residue (PHE, TYR, TRP, HIS)."""
    rname = res_name.upper()
    if rname not in AROMATIC_RESIDUES:
        return None
    ring_names = set(PROTEIN_RING_ATOMS.get(rname, ()))
    ring_atoms = [a for a in res_atoms if str(a.get("name", "")).strip().upper() in ring_names]
    if len(ring_atoms) < 3:
        # Fallback: take all non-backbone heavy sidechain atoms if at least 3 exist
        ring_atoms = [
            a for a in res_atoms
            if str(a.get("name", "")).strip().upper() not in ("N", "CA", "C", "O", "OXT", "CB")
            and str(a.get("elem", "C")).upper() != "H"
        ]
    if len(ring_atoms) < 3:
        return None
    pts = np.array([[float(a["x"]), float(a["y"]), float(a["z"])] for a in ring_atoms], dtype=float)
    center = pts.mean(axis=0)
    centered = pts - center
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    normal = vt[2] if len(vt) >= 3 else np.array([0.0, 0.0, 1.0], dtype=float)
    n_len = float(np.linalg.norm(normal))
    if n_len > 1e-8:
        normal = normal / n_len
    return {
        "center_3d": center,
        "normal_3d": normal,
        "atoms": ring_atoms,
    }


# ---------------------------------------------------------------------------
# Solvent Exposure Calculation for Ligand Atoms
# ---------------------------------------------------------------------------
def compute_ligand_solvent_exposure(
    ligand_atoms: list[dict],
    protein_atoms: list[dict],
    probe_radius: float = 1.4,
    n_sphere_points: int = 64,
) -> list[dict]:
    """Compute solvent exposure fraction for each ligand atom in the binding pocket.

    Uses a Fibonacci sphere test grid around each ligand atom to measure what fraction
    of the ligand atom's isolated solvent-accessible surface remains unburied by
    surrounding protein atoms.
    """
    n_lig = len(ligand_atoms)
    if n_lig == 0:
        return []

    # Generate unit Fibonacci sphere
    idx = np.arange(n_sphere_points, dtype=float)
    phi = math.pi * (3.0 - math.sqrt(5.0))
    y = 1.0 - 2.0 * (idx + 0.5) / n_sphere_points
    r_proj = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = idx * phi
    unit_sphere = np.column_stack((r_proj * np.cos(theta), y, r_proj * np.sin(theta)))

    lig_coords = np.array([[float(a["x"]), float(a["y"]), float(a["z"])] for a in ligand_atoms], dtype=float)
    lig_radii = np.array(
        [ELEMENTS.get(str(a.get("elem", "C")).upper(), ELEMENTS["DEFAULT"])["vdw"] + probe_radius for a in ligand_atoms],
        dtype=float,
    )

    if protein_atoms:
        prot_coords = np.array([[float(a["x"]), float(a["y"]), float(a["z"])] for a in protein_atoms], dtype=float)
        prot_radii = np.array(
            [ELEMENTS.get(str(a.get("elem", "C")).upper(), ELEMENTS["DEFAULT"])["vdw"] + probe_radius for a in protein_atoms],
            dtype=float,
        )
        prot_tree = cKDTree(prot_coords)
        max_prot_r = float(np.max(prot_radii))
    else:
        prot_coords = np.zeros((0, 3), dtype=float)
        prot_radii = np.zeros(0, dtype=float)
        prot_tree = None
        max_prot_r = 0.0

    results = []
    for i in range(n_lig):
        r_i = lig_radii[i]
        pts = lig_coords[i] + r_i * unit_sphere  # (M, 3)

        # Occlusion by other ligand atoms
        open_mask = np.ones(n_sphere_points, dtype=bool)
        for j in range(n_lig):
            if i == j:
                continue
            if np.linalg.norm(lig_coords[i] - lig_coords[j]) >= r_i + lig_radii[j]:
                continue
            d_sq = np.sum((pts - lig_coords[j]) ** 2, axis=1)
            open_mask &= d_sq >= (lig_radii[j] ** 2)

        isolated_open = int(np.sum(open_mask))
        if isolated_open == 0:
            results.append({"atom_index": i, "exposure_fraction": 0.0, "is_solvent_exposed": False})
            continue

        # Occlusion by nearby protein atoms
        complex_mask = open_mask.copy()
        if prot_tree is not None:
            near_prot = prot_tree.query_ball_point(lig_coords[i], r=r_i + max_prot_r)
            for p_idx in near_prot:
                r_p = prot_radii[p_idx]
                d_sq = np.sum((pts - prot_coords[p_idx]) ** 2, axis=1)
                complex_mask &= d_sq >= (r_p * r_p)

        complex_open = int(np.sum(complex_mask))
        # Relative solvent exposure of this ligand atom (unburied fraction of its free-ligand surface)
        rel_exposure = float(complex_open) / float(max(1, isolated_open))
        buried_by_protein = float(isolated_open - complex_open) / float(max(1, isolated_open))
        is_exposed = (complex_open >= 3) and (rel_exposure >= 0.55)
        results.append({
            "atom_index": i,
            "exposure_fraction": round(rel_exposure, 3),
            "buried_fraction": round(buried_by_protein, 3),
            "is_solvent_exposed": bool(is_exposed),
        })
    return results


# ---------------------------------------------------------------------------
# 2 & 3. Pocket Detection, Interaction Classification & Radial Layout
# ---------------------------------------------------------------------------
def _determine_hbond_direction(lig_atom: dict, prot_atom: dict) -> tuple[str, str]:
    """Determine (donor, acceptor) roles ('ligand' or 'residue') for an H-bond pair."""
    rname = str(prot_atom.get("res_name", "UNK")).strip().upper()
    pname = str(prot_atom.get("name", "")).strip().upper()
    lelem = str(lig_atom.get("elem", "C")).strip().upper()
    lname = str(lig_atom.get("name", "")).strip().upper()

    if (rname, pname) in PROTEIN_DONOR_ATOMS or ("ANY", pname) in PROTEIN_DONOR_ATOMS:
        return ("residue", "ligand")
    if (rname, pname) in PROTEIN_ACCEPTOR_ATOMS or ("ANY", pname) in PROTEIN_ACCEPTOR_ATOMS:
        return ("ligand", "residue")
    if (rname, pname) in PROTEIN_AMBILABILE_ATOMS:
        # If ligand atom is a typical acceptor (carbonyl O, ring N, F), residue donates
        if lelem in ("O", "F") and not lname.startswith(("OH", "HO")):
            return ("residue", "ligand")
        return ("ligand", "residue")
    if lelem == "N":
        return ("ligand", "residue")
    return ("residue", "ligand")


def _is_salt_bridge_pair(lig_atom: dict, prot_atom: dict, distance: float, cutoff: float = 4.0) -> tuple[bool, str]:
    """Check if (lig_atom, prot_atom) forms a salt bridge within ``cutoff`` Angstroms.

    Returns ``(is_salt, role_of_residue)`` where ``role_of_residue`` is ``'cation'`` or ``'anion'``.
    """
    if distance > cutoff:
        return (False, "")
    rname = str(prot_atom.get("res_name", "UNK")).strip().upper()
    pname = str(prot_atom.get("name", "")).strip().upper()
    lelem = str(lig_atom.get("elem", "C")).strip().upper()

    # Basic (cationic) protein sidechain + anionic ligand oxygen/phosphate/carboxylate
    if rname in BASIC_RESIDUE_ATOMS and pname in BASIC_RESIDUE_ATOMS[rname]:
        if lelem in ("O", "S") or "O" in str(lig_atom.get("name", "")).upper():
            return (True, "cation")

    # Acidic (anionic) protein sidechain + cationic ligand nitrogen
    if rname in ACIDIC_RESIDUE_ATOMS and pname in ACIDIC_RESIDUE_ATOMS[rname]:
        if lelem == "N":
            return (True, "anion")

    return (False, "")


def _layout_pocket_residues_radially(
    ligand_coords_2d: np.ndarray,
    ligand_coords_3d: np.ndarray,
    pca_axes: np.ndarray,
    pocket_residues: list[dict],
) -> None:
    """Assign 2D coordinates ``pos_2d`` and ``angle_rad`` in-place for each pocket residue.

    Each residue is placed along the outward radial vector from the ligand atom/ring
    it interacts with, followed by angular collision relaxation so residue capsules
    never overlap each other or the ligand.
    """
    if not pocket_residues:
        return

    n_lig = len(ligand_coords_2d)
    lig_center_2d = ligand_coords_2d.mean(axis=0) if n_lig > 0 else np.zeros(2, dtype=float)
    lig_center_3d = ligand_coords_3d.mean(axis=0) if n_lig > 0 else np.zeros(3, dtype=float)
    lig_radii = np.linalg.norm(ligand_coords_2d - lig_center_2d, axis=1) if n_lig > 0 else np.array([1.5])
    max_lig_r = float(np.max(lig_radii)) if len(lig_radii) > 0 else 1.5

    # Compute initial outward radial angle for each residue
    for res in pocket_residues:
        anchor_2d = np.asarray(res.get("anchor_2d", lig_center_2d), dtype=float)
        v_rad = anchor_2d - lig_center_2d
        norm_rad = float(np.linalg.norm(v_rad))

        # Project 3D vector from ligand centroid to residue contact atom onto PCA plane
        res_pt_3d = np.asarray(res.get("contact_coord_3d", lig_center_3d), dtype=float)
        v_pca = (res_pt_3d - lig_center_3d) @ pca_axes
        norm_pca = float(np.linalg.norm(v_pca))

        if norm_rad > 0.35 and norm_pca > 0.35:
            u_rad = v_rad / norm_rad
            u_pca = v_pca / norm_pca
            # Ensure outward direction away from ligand core
            if float(np.dot(u_rad, u_pca)) >= 0.0:
                u_dir = 0.65 * u_rad + 0.35 * u_pca
            else:
                u_dir = u_rad
        elif norm_rad > 0.25:
            u_dir = v_rad / norm_rad
        elif norm_pca > 0.15:
            u_dir = v_pca / norm_pca
        else:
            u_dir = np.array([1.0, 0.0], dtype=float)

        u_norm = float(np.linalg.norm(u_dir))
        if u_norm < 1e-6:
            u_dir = np.array([1.0, 0.0], dtype=float)
        else:
            u_dir = u_dir / u_norm

        res["angle_rad"] = float(math.atan2(u_dir[1], u_dir[0]))

    # Sort by angle and de-crowd angularly so capsules never collide
    n_res = len(pocket_residues)
    if n_res > 1:
        order = sorted(range(n_res), key=lambda k: pocket_residues[k]["angle_rad"])
        angles = np.array([pocket_residues[k]["angle_rad"] for k in order], dtype=float)
        min_sep = min(math.radians(28.0), (2.0 * math.pi * 0.88) / n_res)

        for _ in range(80):
            moved = False
            for idx_a in range(n_res):
                idx_b = (idx_a + 1) % n_res
                diff = angles[idx_b] - angles[idx_a]
                if idx_b == 0:
                    diff += 2.0 * math.pi
                if diff < min_sep:
                    push = 0.5 * (min_sep - diff + 1e-3)
                    angles[idx_a] -= push
                    angles[idx_b] += push
                    moved = True
            if not moved:
                break

        for pos_idx, k in enumerate(order):
            # Wrap back to (-pi, pi]
            ang = float((angles[pos_idx] + math.pi) % (2.0 * math.pi) - math.pi)
            pocket_residues[k]["angle_rad"] = ang

    # Place each residue along its outward radial ray at a clean distance
    base_orbit_r = max(max_lig_r + 3.4, 4.6)
    for res in pocket_residues:
        ang = res["angle_rad"]
        u_dir = np.array([math.cos(ang), math.sin(ang)], dtype=float)
        anchor_2d = np.asarray(res.get("anchor_2d", lig_center_2d), dtype=float)

        # Candidate position: outward from anchor_2d, but at least base_orbit_r from center
        cand = anchor_2d + 3.3 * u_dir
        if float(np.linalg.norm(cand - lig_center_2d)) < base_orbit_r:
            cand = lig_center_2d + base_orbit_r * u_dir

        # Push outward if still closer than 3.0 A to any ligand atom
        for _ in range(12):
            if n_lig == 0:
                break
            d_min_lig = float(np.min(np.linalg.norm(ligand_coords_2d - cand, axis=1)))
            if d_min_lig >= 3.0:
                break
            cand = cand + 0.45 * u_dir

        res["pos_2d"] = (float(cand[0]), float(cand[1]))


def analyze_ligand_interactions(
    atoms: list[dict],
    ligand_chain: str | None = None,
    ligand_resi: int | None = None,
    ligand_name: str | None = None,
    cutoff: float = 4.0,
) -> dict[str, Any]:
    """Perform complete 2D ligand-pocket interaction analysis (PoseView style).

    Identifies the target ligand (or uses fallback synthetic split if all atoms are
    unlabelled), projects the ligand onto 2D, detects surrounding pocket residues
    within ``cutoff`` (default 4.0 A), classifies H-bonds, salt bridges, pi-pi
    stacking, hydrophobic contacts, and solvent exposure, and computes radial 2D
    residue coordinates.
    """
    atoms = _ensure_atom_categories(atoms)
    if not atoms:
        return {
            "ligand_info": None,
            "ligand_atoms": [],
            "ligand_bonds": [],
            "ligand_coords_2d": np.zeros((0, 2), dtype=float),
            "ligand_rings": [],
            "solvent_exposure": [],
            "pocket_residues": [],
            "interactions": [],
            "counts": {"hbond": 0, "salt_bridge": 0, "pi_stacking": 0, "hydrophobic": 0},
        }

    ligands = list_structure_ligands(atoms, include_inorganic=True)

    # Select requested ligand or best organic ligand
    selected_lig = None
    if ligands:
        for lig in ligands:
            if ligand_chain is not None and lig["chain"] != ligand_chain:
                continue
            if ligand_resi is not None and lig["resi"] != int(ligand_resi):
                continue
            if ligand_name is not None and lig["res_name"].upper() != ligand_name.upper():
                continue
            selected_lig = lig
            break
        if selected_lig is None:
            selected_lig = ligands[0]
    else:
        # Fallback if a minimal synthetic test passes only polymer residues:
        # treat the last residue as the ligand so 2D diagram generation still works.
        first_model = atoms[0].get("model", 1)
        by_res: dict[tuple, list[tuple[int, dict]]] = {}
        for idx, a in enumerate(atoms):
            if a.get("model", 1) == first_model and a.get("category") != "solvent":
                k = (a.get("chain", "A"), int(a.get("resi", 1)), a.get("icode", ""), a.get("res_name", "LIG"))
                by_res.setdefault(k, []).append((idx, a))
        if by_res:
            last_k = list(by_res.keys())[-1]
            pairs = by_res[last_k]
            selected_lig = {
                "chain": last_k[0],
                "resi": last_k[1],
                "icode": last_k[2],
                "res_name": last_k[3],
                "category": "organic",
                "n_atoms": len(pairs),
                "n_heavy": len(pairs),
                "atom_indices": [i for i, _ in pairs],
                "atoms": [a for _, a in pairs],
                "label": f"{last_k[3]} (Chain {last_k[0]} #{last_k[1]}{last_k[2]})",
            }

    if selected_lig is None or not selected_lig["atoms"]:
        return {
            "ligand_info": None,
            "ligand_atoms": [],
            "ligand_bonds": [],
            "ligand_coords_2d": np.zeros((0, 2), dtype=float),
            "ligand_rings": [],
            "solvent_exposure": [],
            "pocket_residues": [],
            "interactions": [],
            "counts": {"hbond": 0, "salt_bridge": 0, "pi_stacking": 0, "hydrophobic": 0},
        }

    lig_atoms = selected_lig["atoms"]
    lig_set = set(selected_lig["atom_indices"])
    lig_bonds = _perceive_ligand_bonds(lig_atoms)
    lig_coords_3d = np.array([[float(a["x"]), float(a["y"]), float(a["z"])] for a in lig_atoms], dtype=float)
    lig_coords_2d, pca_axes = project_ligand_2d(lig_atoms, bonds=lig_bonds, optimize=True, return_axes=True)

    # Detect ligand aromatic rings and attach 2D ring centers
    lig_rings = detect_aromatic_rings(lig_atoms, lig_bonds, require_planar=True)
    for ring in lig_rings:
        r_idx = ring["indices"]
        ring["center_2d"] = tuple(float(x) for x in lig_coords_2d[r_idx].mean(axis=0))

    # Collect surrounding protein/nucleic atoms in the same model
    first_model = lig_atoms[0].get("model", 1)
    prot_atoms = [
        a for idx, a in enumerate(atoms)
        if idx not in lig_set
        and a.get("model", 1) == first_model
        and a.get("category") == "polymer"
        and str(a.get("elem", "C")).upper() != "H"
    ]

    solvent_exp = compute_ligand_solvent_exposure(lig_atoms, prot_atoms)

    # Group polymer atoms by residue
    res_groups: dict[tuple[str, int, str, str], list[dict]] = {}
    for pa in prot_atoms:
        rkey = (
            str(pa.get("chain") or "A"),
            int(pa.get("resi", 0)),
            str(pa.get("icode", "") or ""),
            str(pa.get("res_name", "UNK")).upper(),
        )
        res_groups.setdefault(rkey, []).append(pa)

    pocket_residues: list[dict] = []
    interactions: list[dict] = []
    counts = {"hbond": 0, "salt_bridge": 0, "pi_stacking": 0, "hydrophobic": 0}

    for rkey, r_atoms in sorted(res_groups.items(), key=lambda x: (x[0][0], x[0][1], x[0][2])):
        ch, resi, icode, rname = rkey
        r_coords = np.array([[float(a["x"]), float(a["y"]), float(a["z"])] for a in r_atoms], dtype=float)

        # Pairwise distance matrix between ligand heavy atoms (N_lig) and residue atoms (N_res)
        diff = lig_coords_3d[:, None, :] - r_coords[None, :, :]
        d_mat = np.linalg.norm(diff, axis=-1)
        min_idx_flat = int(np.argmin(d_mat))
        best_lig_idx, best_res_idx = divmod(min_idx_flat, len(r_atoms))
        min_dist = float(d_mat[best_lig_idx, best_res_idx])

        # Check pi-pi stacking with aromatic residues even if centroid is up to 5.5 A
        pi_hit = None
        if rname in AROMATIC_RESIDUES and lig_rings and min_dist <= min(cutoff + 0.8, 4.5):
            prot_ring = _extract_protein_aromatic_ring(r_atoms, rname)
            if prot_ring is not None:
                best_ring_d = 999.0
                best_lig_ring = None
                for lring in lig_rings:
                    c_dist = float(np.linalg.norm(lring["center_3d"] - prot_ring["center_3d"]))
                    if c_dist < best_ring_d:
                        best_ring_d = c_dist
                        best_lig_ring = lring
                if best_lig_ring is not None and best_ring_d <= 5.5:
                    cos_ang = float(np.clip(np.abs(np.dot(best_lig_ring["normal_3d"], prot_ring["normal_3d"])), 0.0, 1.0))
                    ang_deg = float(math.degrees(math.acos(cos_ang)))
                    stack_mode = "t_shaped" if ang_deg >= 50.0 else "parallel"
                    pi_hit = {
                        "type": "pi_stacking",
                        "stacking_mode": stack_mode,
                        "distance": round(best_ring_d, 2),
                        "angle_deg": round(ang_deg, 1),
                        "ligand_ring": best_lig_ring,
                        "anchor_2d": best_lig_ring["center_2d"],
                    }

        if min_dist > cutoff and pi_hit is None:
            continue

        res_label = f"{rname} {resi}{icode}"
        res_interactions: list[dict] = []

        # 1. Check Salt Bridges (d <= min(cutoff, 4.0))
        salt_cutoff = min(cutoff, 4.0)
        best_salt = None
        for li, la in enumerate(lig_atoms):
            for ri, pa in enumerate(r_atoms):
                d_val = float(d_mat[li, ri])
                is_sb, res_charge_role = _is_salt_bridge_pair(la, pa, d_val, cutoff=salt_cutoff)
                if is_sb and (best_salt is None or d_val < best_salt["distance"]):
                    best_salt = {
                        "type": "salt_bridge",
                        "distance": round(d_val, 2),
                        "ligand_atom_idx": li,
                        "ligand_atom": la["name"],
                        "residue_atom": pa["name"],
                        "residue_charge": "+" if res_charge_role == "cation" else "-",
                        "ligand_charge": "-" if res_charge_role == "cation" else "+",
                        "anchor_2d": (float(lig_coords_2d[li, 0]), float(lig_coords_2d[li, 1])),
                    }
        if best_salt is not None:
            res_interactions.append(best_salt)
            counts["salt_bridge"] += 1

        # 2. Check Hydrogen Bonds (2.0 <= d <= 3.5 A between polar N/O/S/F atoms)
        hbond_max = min(cutoff, 3.5)
        best_hbond = None
        for li, la in enumerate(lig_atoms):
            lelem = str(la.get("elem", "C")).upper()
            if lelem not in ("N", "O", "S", "F"):
                continue
            for ri, pa in enumerate(r_atoms):
                pelem = str(pa.get("elem", "C")).upper()
                if pelem not in ("N", "O", "S"):
                    continue
                d_val = float(d_mat[li, ri])
                if 2.0 <= d_val <= hbond_max:
                    # Skip if this exact atom pair is already recorded as a salt bridge
                    if best_salt is not None and best_salt["ligand_atom_idx"] == li and best_salt["residue_atom"] == pa["name"]:
                        continue
                    donor, acceptor = _determine_hbond_direction(la, pa)
                    if best_hbond is None or d_val < best_hbond["distance"]:
                        best_hbond = {
                            "type": "hbond",
                            "distance": round(d_val, 2),
                            "ligand_atom_idx": li,
                            "ligand_atom": la["name"],
                            "residue_atom": pa["name"],
                            "donor": donor,
                            "acceptor": acceptor,
                            "anchor_2d": (float(lig_coords_2d[li, 0]), float(lig_coords_2d[li, 1])),
                        }
        if best_hbond is not None:
            res_interactions.append(best_hbond)
            counts["hbond"] += 1

        # 3. Add pi-pi stacking if detected
        if pi_hit is not None:
            res_interactions.append(pi_hit)
            counts["pi_stacking"] += 1

        # 4. Hydrophobic contact if within cutoff and no polar/pi bond, OR if apolar C-C contact exists
        has_cc_contact = False
        best_cc_li = best_lig_idx
        best_cc_d = min_dist
        for li, la in enumerate(lig_atoms):
            if str(la.get("elem", "C")).upper() in ("C", "S", "F", "CL", "BR", "I"):
                for ri, pa in enumerate(r_atoms):
                    if str(pa.get("elem", "C")).upper() in ("C", "S"):
                        d_val = float(d_mat[li, ri])
                        if d_val <= cutoff and (not has_cc_contact or d_val < best_cc_d):
                            has_cc_contact = True
                            best_cc_d = d_val
                            best_cc_li = li

        if not res_interactions or (rname in HYDROPHOBIC_RESIDUES and has_cc_contact and best_salt is None and best_hbond is None):
            if not any(it["type"] == "hydrophobic" for it in res_interactions):
                hyd_entry = {
                    "type": "hydrophobic",
                    "distance": round(best_cc_d if has_cc_contact else min_dist, 2),
                    "ligand_atom_idx": best_cc_li,
                    "ligand_atom": lig_atoms[best_cc_li]["name"],
                    "residue_atom": r_atoms[best_res_idx]["name"],
                    "anchor_2d": (float(lig_coords_2d[best_cc_li, 0]), float(lig_coords_2d[best_cc_li, 1])),
                }
                res_interactions.append(hyd_entry)
                counts["hydrophobic"] += 1

        primary_anchor = res_interactions[0]["anchor_2d"]
        contact_atom_3d = r_coords[best_res_idx]

        res_record = {
            "chain": ch,
            "resi": resi,
            "icode": icode,
            "res_name": rname,
            "label": res_label,
            "full_label": f"{ch}:{res_label}",
            "min_dist": round(min_dist, 2),
            "closest_ligand_idx": best_lig_idx,
            "anchor_2d": primary_anchor,
            "contact_coord_3d": (float(contact_atom_3d[0]), float(contact_atom_3d[1]), float(contact_atom_3d[2])),
            "interactions": res_interactions,
            "primary_type": res_interactions[0]["type"],
        }
        pocket_residues.append(res_record)
        for it in res_interactions:
            it_copy = dict(it)
            it_copy["residue_chain"] = ch
            it_copy["residue_resi"] = resi
            it_copy["residue_name"] = rname
            it_copy["residue_label"] = res_label
            interactions.append(it_copy)

    _layout_pocket_residues_radially(lig_coords_2d, lig_coords_3d, pca_axes, pocket_residues)

    return {
        "ligand_info": {
            "chain": selected_lig["chain"],
            "resi": selected_lig["resi"],
            "icode": selected_lig["icode"],
            "res_name": selected_lig["res_name"],
            "category": selected_lig["category"],
            "n_atoms": selected_lig["n_atoms"],
            "label": selected_lig["label"],
        },
        "ligand_atoms": lig_atoms,
        "ligand_bonds": lig_bonds,
        "ligand_coords_2d": lig_coords_2d,
        "ligand_rings": lig_rings,
        "solvent_exposure": solvent_exp,
        "pocket_residues": pocket_residues,
        "interactions": interactions,
        "counts": counts,
    }


# ---------------------------------------------------------------------------
# 4. Pure Vector SVG Renderer (W3C Standard SVG, Zero Heavy Dependencies)
# ---------------------------------------------------------------------------
def _sunburst_arc_svg(
    cx: float,
    cy: float,
    rx: float,
    ry: float,
    target_x: float,
    target_y: float,
    color: str = "#16a34a",
) -> list[str]:
    """Build SVG elements (<path> + eyelash spoke <line>s) for a PoseView/LigPlot
    hydrophobic sunburst arc on the side of the residue capsule facing (target_x, target_y).
    """
    ang_center = math.atan2(target_y - cy, target_x - cx)
    half_span = math.radians(52.0)
    ang_start = ang_center - half_span
    ang_end = ang_center + half_span

    arc_rx = rx + 6.0
    arc_ry = ry + 6.0

    # Sample arc points
    n_pts = 15
    angs = [ang_start + (ang_end - ang_start) * k / (n_pts - 1) for k in range(n_pts)]
    pts = [(cx + arc_rx * math.cos(a), cy + arc_ry * math.sin(a)) for a in angs]
    d_cmd = f"M {pts[0][0]:.2f} {pts[0][1]:.2f} " + " ".join(f"L {p[0]:.2f} {p[1]:.2f}" for p in pts[1:])
    elems = [
        f'<path class="hydrophobic-arc" d="{d_cmd}" fill="none" stroke="{color}" stroke-width="2.0" stroke-linecap="round"/>'
    ]

    # Eyelash spokes radiating outward toward the ligand
    n_spokes = 7
    spoke_len = 6.5
    for k in range(n_spokes):
        a = ang_start + (ang_end - ang_start) * (k + 0.5) / n_spokes
        x1 = cx + arc_rx * math.cos(a)
        y1 = cy + arc_ry * math.sin(a)
        x2 = x1 + spoke_len * math.cos(a)
        y2 = y1 + spoke_len * math.sin(a)
        elems.append(
            f'<line class="hydrophobic-spoke" x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{color}" stroke-width="1.6" stroke-linecap="round"/>'
        )
    return elems


def generate_interaction_svg(
    atoms_or_analysis: list[dict] | dict[str, Any],
    ligand_chain: str | None = None,
    ligand_resi: int | None = None,
    ligand_name: str | None = None,
    cutoff: float = 4.0,
    width: int = 920,
    height: int = 700,
    dark_mode: bool = False,
) -> str:
    """Render a publication-grade 2D Ligand Interaction Diagram (PoseView style) as pure W3C SVG.

    Parameters
    ----------
    atoms_or_analysis : list[dict] or dict
        Either a list of structure atom dicts or a precomputed dict from
        ``analyze_ligand_interactions``.
    ligand_chain, ligand_resi, ligand_name : optional filters
        Select a specific ligand when ``atoms_or_analysis`` is an atom list.
    cutoff : float
        Pocket distance cutoff in Angstroms (default 4.0 A).
    width, height : int
        SVG canvas dimensions in pixels.
    dark_mode : bool
        If True, renders on a dark scientific canvas; otherwise crisp white publication canvas.

    Returns
    -------
    svg_text : str
        Valid XML W3C SVG document string starting with ``<svg ...>`` and ending with ``</svg>``.
    """
    if isinstance(atoms_or_analysis, dict) and "ligand_coords_2d" in atoms_or_analysis:
        analysis = atoms_or_analysis
    else:
        analysis = analyze_ligand_interactions(
            list(atoms_or_analysis),
            ligand_chain=ligand_chain,
            ligand_resi=ligand_resi,
            ligand_name=ligand_name,
            cutoff=cutoff,
        )

    bg_color = "#0f172a" if dark_mode else "#ffffff"
    panel_border = "#334155" if dark_mode else "#cbd5e1"
    title_color = "#f8fafc" if dark_mode else "#0f172a"
    subtitle_color = "#94a3b8" if dark_mode else "#475569"
    bond_color = "#cbd5e1" if dark_mode else "#1e293b"
    atom_bg = "#0f172a" if dark_mode else "#ffffff"
    legend_bg = "#1e293b" if dark_mode else "#f8fafc"

    lig_info = analysis.get("ligand_info")
    lig_atoms = analysis.get("ligand_atoms", [])
    lig_bonds = analysis.get("ligand_bonds", [])
    coords_2d = np.asarray(analysis.get("ligand_coords_2d", np.zeros((0, 2))), dtype=float)
    lig_rings = analysis.get("ligand_rings", [])
    solvent_exp = analysis.get("solvent_exposure", [])
    pocket_residues = analysis.get("pocket_residues", [])

    svg_lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}">',
        "  <defs>",
        '    <marker id="hbond-arrow" viewBox="0 0 10 10" refX="7" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">',
        '      <path d="M 0 1.5 L 8.5 5 L 0 8.5 z" fill="#0284c7"/>',
        "    </marker>",
        '    <radialGradient id="solvent-halo-grad" cx="50%" cy="50%" r="50%">',
        '      <stop offset="0%" stop-color="#38bdf8" stop-opacity="0.38"/>',
        '      <stop offset="70%" stop-color="#60a5fa" stop-opacity="0.18"/>',
        '      <stop offset="100%" stop-color="#93c5fd" stop-opacity="0.0"/>',
        "    </radialGradient>",
        "  </defs>",
        f'  <rect x="0" y="0" width="{width}" height="{height}" fill="{bg_color}"/>',
        f'  <rect x="8" y="8" width="{width - 16}" height="{height - 16}" rx="10" ry="10" fill="none" stroke="{panel_border}" stroke-width="1.2"/>',
    ]

    # Header
    if lig_info:
        hdr_title = _html.escape(f"2D Ligand Interaction Diagram — {lig_info['label']}")
        counts = analysis.get("counts", {})
        hdr_sub = _html.escape(
            f"PoseView / IUPAC Symbology  |  Cutoff <= {cutoff:.1f} Å  |  "
            f"H-Bonds: {counts.get('hbond', 0)}  |  Salt Bridges: {counts.get('salt_bridge', 0)}  |  "
            f"π-π Stacking: {counts.get('pi_stacking', 0)}  |  Hydrophobic: {counts.get('hydrophobic', 0)}"
        )
    else:
        hdr_title = "2D Ligand Interaction Diagram"
        hdr_sub = "No ligand atoms found in the current structure."

    svg_lines.append(
        f'  <text x="{width / 2:.1f}" y="34" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" '
        f'font-size="16" font-weight="bold" fill="{title_color}">{hdr_title}</text>'
    )
    svg_lines.append(
        f'  <text x="{width / 2:.1f}" y="54" text-anchor="middle" font-family="Segoe UI, Arial, sans-serif" '
        f'font-size="11.5" fill="{subtitle_color}">{hdr_sub}</text>'
    )

    if len(lig_atoms) == 0:
        svg_lines.append(
            f'  <text x="{width / 2:.1f}" y="{height / 2:.1f}" text-anchor="middle" '
            f'font-family="Segoe UI, Arial, sans-serif" font-size="14" fill="{subtitle_color}">'
            "No organic or inorganic ligand available for 2D projection.</text>"
        )
        svg_lines.append("</svg>")
        return "\n".join(svg_lines)

    # Coordinate transformation: map Angstrom 2D space -> SVG viewport
    all_pts = [coords_2d]
    if pocket_residues:
        res_pts = np.array([r["pos_2d"] for r in pocket_residues], dtype=float)
        all_pts.append(res_pts)
    combined_pts = np.vstack(all_pts)
    min_xy = combined_pts.min(axis=0)
    max_xy = combined_pts.max(axis=0)
    span_xy = np.maximum(max_xy - min_xy, 4.0)
    center_ang = 0.5 * (min_xy + max_xy)

    draw_top = 74.0
    draw_bottom = height - 68.0
    draw_left = 85.0
    draw_right = width - 85.0
    avail_w = max(200.0, draw_right - draw_left)
    avail_h = max(200.0, draw_bottom - draw_top)

    scale = min(avail_w / (span_xy[0] + 4.2), avail_h / (span_xy[1] + 4.2))
    scale = float(np.clip(scale, 20.0, 46.0))
    cx_canvas = 0.5 * (draw_left + draw_right)
    cy_canvas = 0.5 * (draw_top + draw_bottom)

    def to_px(pt_ang: tuple[float, float] | np.ndarray) -> tuple[float, float]:
        px = cx_canvas + (float(pt_ang[0]) - float(center_ang[0])) * scale
        py = cy_canvas - (float(pt_ang[1]) - float(center_ang[1])) * scale
        return (px, py)

    lig_px = [to_px(coords_2d[i]) for i in range(len(lig_atoms))]

    # 1. Solvent Exposure Contour (Blue Halo around solvent-accessible ligand atoms)
    svg_lines.append('  <g id="solvent-exposure">')
    for exp in solvent_exp:
        if exp.get("is_solvent_exposed"):
            idx = int(exp["atom_index"])
            if 0 <= idx < len(lig_px):
                px, py = lig_px[idx]
                halo_r = max(18.0, 0.78 * scale * (0.65 + 0.5 * float(exp.get("exposure_fraction", 0.5))))
                svg_lines.append(
                    f'    <circle class="solvent-halo" cx="{px:.2f}" cy="{py:.2f}" r="{halo_r:.2f}" '
                    'fill="url(#solvent-halo-grad)" stroke="#60a5fa" stroke-width="1.0" '
                    'stroke-dasharray="3,3" stroke-opacity="0.55"/>'
                )
    svg_lines.append("  </g>")

    # 2. Interaction Lines (H-Bonds, Salt Bridges, pi-pi Stacking, Hydrophobic Sunbursts)
    svg_lines.append('  <g id="interactions">')
    capsule_rx = 34.0
    capsule_ry = 16.0

    for res in pocket_residues:
        rx_px, ry_px = to_px(res["pos_2d"])
        for inter in res.get("interactions", []):
            itype = inter["type"]
            ax_px, ay_px = to_px(inter["anchor_2d"])

            # Shorten line endpoint to the perimeter of the residue capsule
            dx = rx_px - ax_px
            dy = ry_px - ay_px
            dist_px = math.hypot(dx, dy)
            if dist_px > 1e-3:
                ux = dx / dist_px
                uy = dy / dist_px
            else:
                ux, uy = 1.0, 0.0

            # Elliptical radius along (ux, uy)
            ell_r = (capsule_rx * capsule_ry) / max(1.0, math.hypot(capsule_ry * ux, capsule_rx * uy))
            end_x = rx_px - ux * (ell_r + 4.0)
            end_y = ry_px - uy * (ell_r + 4.0)
            start_x = ax_px + ux * 8.0
            start_y = ay_px + uy * 8.0

            if itype == "hbond":
                # Donor -> Acceptor blue dashed line with arrowhead and distance label
                if inter.get("donor") == "residue":
                    x1, y1, x2, y2 = end_x, end_y, start_x, start_y
                else:
                    x1, y1, x2, y2 = start_x, start_y, end_x, end_y
                svg_lines.append(
                    f'    <line class="interaction-hbond" x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                    'stroke="#0284c7" stroke-width="2.2" stroke-dasharray="6,4" marker-end="url(#hbond-arrow)"/>'
                )
                mx = 0.5 * (x1 + x2)
                my = 0.5 * (y1 + y2)
                d_txt = f"{inter['distance']:.1f} Å"
                svg_lines.append(
                    f'    <rect x="{mx - 20:.2f}" y="{my - 8.5:.2f}" width="40" height="15" rx="4" ry="4" '
                    f'fill="{atom_bg}" fill-opacity="0.9" stroke="#0284c7" stroke-width="0.8"/>'
                )
                svg_lines.append(
                    f'    <text class="hbond-distance" x="{mx:.2f}" y="{my + 2.8:.2f}" text-anchor="middle" '
                    'font-family="Segoe UI, Arial, sans-serif" font-size="9.5" font-weight="bold" '
                    f'fill="#0284c7">{d_txt}</text>'
                )

            elif itype == "salt_bridge":
                # Parallel double lines + red/blue charge circles
                nx, ny = -uy * 2.6, ux * 2.6
                svg_lines.append(
                    f'    <line class="interaction-salt-bridge" x1="{start_x + nx:.2f}" y1="{start_y + ny:.2f}" '
                    f'x2="{end_x + nx:.2f}" y2="{end_y + ny:.2f}" stroke="#e11d48" stroke-width="1.8" stroke-dasharray="5,3"/>'
                )
                svg_lines.append(
                    f'    <line class="interaction-salt-bridge" x1="{start_x - nx:.2f}" y1="{start_y - ny:.2f}" '
                    f'x2="{end_x - nx:.2f}" y2="{end_y - ny:.2f}" stroke="#2563eb" stroke-width="1.8" stroke-dasharray="5,3"/>'
                )
                # Charge circles at ligand end and residue end
                lig_chg = inter.get("ligand_charge", "-")
                res_chg = inter.get("residue_charge", "+")
                lig_col = "#ef4444" if lig_chg == "-" else "#3b82f6"
                res_col = "#ef4444" if res_chg == "-" else "#3b82f6"
                c1x, c1y = start_x + ux * 6.0, start_y + uy * 6.0
                c2x, c2y = end_x - ux * 6.0, end_y - uy * 6.0
                svg_lines.append(
                    f'    <circle class="salt-charge-circle" cx="{c1x:.2f}" cy="{c1y:.2f}" r="6.5" '
                    f'fill="{lig_col}" stroke="#ffffff" stroke-width="1.0"/>'
                )
                svg_lines.append(
                    f'    <text x="{c1x:.2f}" y="{c1y + 3.2:.2f}" text-anchor="middle" '
                    f'font-family="Segoe UI, Arial, sans-serif" font-size="10" font-weight="bold" fill="#ffffff">{lig_chg}</text>'
                )
                svg_lines.append(
                    f'    <circle class="salt-charge-circle" cx="{c2x:.2f}" cy="{c2y:.2f}" r="6.5" '
                    f'fill="{res_col}" stroke="#ffffff" stroke-width="1.0"/>'
                )
                svg_lines.append(
                    f'    <text x="{c2x:.2f}" y="{c2y + 3.2:.2f}" text-anchor="middle" '
                    f'font-family="Segoe UI, Arial, sans-serif" font-size="10" font-weight="bold" fill="#ffffff">{res_chg}</text>'
                )
                mx = 0.5 * (start_x + end_x)
                my = 0.5 * (start_y + end_y)
                d_txt = f"{inter['distance']:.1f} Å"
                svg_lines.append(
                    f'    <text x="{mx:.2f}" y="{my - 5.0:.2f}" text-anchor="middle" '
                    f'font-family="Segoe UI, Arial, sans-serif" font-size="9" font-weight="bold" fill="#e11d48">{d_txt}</text>'
                )

            elif itype == "pi_stacking":
                # Parallel purple dashed lines between aromatic rings
                nx, ny = -uy * 3.0, ux * 3.0
                svg_lines.append(
                    f'    <line class="interaction-pi-stacking" x1="{ax_px + nx:.2f}" y1="{ay_px + ny:.2f}" '
                    f'x2="{end_x + nx:.2f}" y2="{end_y + ny:.2f}" stroke="#9333ea" stroke-width="1.9" stroke-dasharray="5,4"/>'
                )
                svg_lines.append(
                    f'    <line class="interaction-pi-stacking" x1="{ax_px - nx:.2f}" y1="{ay_px - ny:.2f}" '
                    f'x2="{end_x - nx:.2f}" y2="{end_y - ny:.2f}" stroke="#9333ea" stroke-width="1.9" stroke-dasharray="5,4"/>'
                )
                mx = 0.5 * (ax_px + end_x)
                my = 0.5 * (ay_px + end_y)
                svg_lines.append(
                    f'    <circle cx="{mx:.2f}" cy="{my:.2f}" r="9" fill="{atom_bg}" stroke="#9333ea" stroke-width="1.2"/>'
                )
                svg_lines.append(
                    f'    <text x="{mx:.2f}" y="{my + 3.0:.2f}" text-anchor="middle" '
                    'font-family="Segoe UI, Arial, sans-serif" font-size="8.5" font-weight="bold" fill="#9333ea">π-π</text>'
                )

            elif itype == "hydrophobic":
                # Sunburst arc with radiating spokes around the residue capsule facing the ligand
                arc_elems = _sunburst_arc_svg(rx_px, ry_px, capsule_rx, capsule_ry, ax_px, ay_px, color="#16a34a")
                for el in arc_elems:
                    svg_lines.append("    " + el)

    svg_lines.append("  </g>")

    # 3. Ligand 2D Covalent Structure (Rings, Bonds & Atoms)
    svg_lines.append('  <g id="ligand-structure">')
    # Draw aromatic ring inner circles
    for ring in lig_rings:
        rcx, rcy = to_px(ring["center_2d"])
        r_pts = [lig_px[idx] for idx in ring["indices"]]
        avg_r = float(np.mean([math.hypot(p[0] - rcx, p[1] - rcy) for p in r_pts]))
        inner_r = max(6.0, 0.58 * avg_r)
        svg_lines.append(
            f'    <circle class="aromatic-ring-circle" cx="{rcx:.2f}" cy="{rcy:.2f}" r="{inner_r:.2f}" '
            'fill="#9333ea" fill-opacity="0.08" stroke="#7e22ce" stroke-width="1.5" stroke-dasharray="4,3"/>'
        )

    # Draw covalent bonds
    for u, v in lig_bonds:
        x1, y1 = lig_px[u]
        x2, y2 = lig_px[v]
        svg_lines.append(
            f'    <line class="ligand-bond" x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{bond_color}" stroke-width="2.6" stroke-linecap="round"/>'
        )

    # Draw ligand atoms (heteroatoms with element badges, carbons as subtle vertices or labels if small ligand)
    show_all_carbon_labels = len(lig_atoms) <= 4
    for i, a in enumerate(lig_atoms):
        px, py = lig_px[i]
        elem = str(a.get("elem", "C")).upper()
        col = ELEMENT_2D_COLORS.get(elem, "#475569")
        if elem == "C" and not show_all_carbon_labels:
            svg_lines.append(
                f'    <circle class="ligand-atom-c" cx="{px:.2f}" cy="{py:.2f}" r="3.4" fill="{bond_color}"/>'
            )
        else:
            lbl = elem.capitalize() if len(elem) > 1 else elem
            svg_lines.append(
                f'    <circle class="ligand-atom-het" cx="{px:.2f}" cy="{py:.2f}" r="9.5" '
                f'fill="{atom_bg}" stroke="{col}" stroke-width="1.8"/>'
            )
            svg_lines.append(
                f'    <text x="{px:.2f}" y="{py + 3.6:.2f}" text-anchor="middle" '
                f'font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="bold" fill="{col}">{_html.escape(lbl)}</text>'
            )
    svg_lines.append("  </g>")

    # 4. Surrounding Pocket Amino Acid Capsules / Circles
    svg_lines.append('  <g id="pocket-residues">')
    type_style = {
        "hbond": ("#e0f2fe" if not dark_mode else "#0c4a6e", "#0284c7", "#0369a1" if not dark_mode else "#bae6fd"),
        "salt_bridge": ("#ffe4e6" if not dark_mode else "#4c0519", "#e11d48", "#be123c" if not dark_mode else "#fecdd3"),
        "pi_stacking": ("#f3e8ff" if not dark_mode else "#3b0764", "#9333ea", "#6b21a8" if not dark_mode else "#e9d5ff"),
        "hydrophobic": ("#dcfce7" if not dark_mode else "#052e16", "#16a34a", "#15803d" if not dark_mode else "#bbf7d0"),
    }

    for res in pocket_residues:
        rx_px, ry_px = to_px(res["pos_2d"])
        ptype = res.get("primary_type", "hydrophobic")
        fill_c, stroke_c, text_c = type_style.get(ptype, type_style["hydrophobic"])
        lbl_text = _html.escape(res["label"])
        chain_sub = _html.escape(f"Chain {res['chain']} ({res['min_dist']:.1f} Å)")

        svg_lines.append(
            f'    <rect class="residue-capsule" x="{rx_px - capsule_rx:.2f}" y="{ry_px - capsule_ry:.2f}" '
            f'width="{2 * capsule_rx:.2f}" height="{2 * capsule_ry:.2f}" rx="{capsule_ry:.2f}" ry="{capsule_ry:.2f}" '
            f'fill="{fill_c}" stroke="{stroke_c}" stroke-width="1.8"/>'
        )
        svg_lines.append(
            f'    <text class="residue-label" x="{rx_px:.2f}" y="{ry_px - 1.0:.2f}" text-anchor="middle" '
            f'font-family="Segoe UI, Arial, sans-serif" font-size="10.5" font-weight="bold" fill="{text_c}">{lbl_text}</text>'
        )
        svg_lines.append(
            f'    <text class="residue-sublabel" x="{rx_px:.2f}" y="{ry_px + 10.0:.2f}" text-anchor="middle" '
            f'font-family="Segoe UI, Arial, sans-serif" font-size="7.8" fill="{subtitle_color}">{chain_sub}</text>'
        )
    svg_lines.append("  </g>")

    # 5. Legend Bar at the Bottom
    leg_y = height - 46.0
    svg_lines.append('  <g id="legend">')
    svg_lines.append(
        f'    <rect x="28" y="{leg_y:.1f}" width="{width - 56}" height="30" rx="6" ry="6" '
        f'fill="{legend_bg}" stroke="{panel_border}" stroke-width="1.0"/>'
    )
    cy_leg = leg_y + 15.0
    # Item 1: H-Bond
    svg_lines.append(
        f'    <line x1="48" y1="{cy_leg:.1f}" x2="82" y2="{cy_leg:.1f}" stroke="#0284c7" '
        'stroke-width="2.0" stroke-dasharray="5,3" marker-end="url(#hbond-arrow)"/>'
    )
    svg_lines.append(
        f'    <text x="90" y="{cy_leg + 4:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" fill="{title_color}">H-Bond (Donor → Acceptor)</text>'
    )
    # Item 2: Salt Bridge
    svg_lines.append(
        f'    <circle cx="255" cy="{cy_leg:.1f}" r="5.5" fill="#ef4444"/>'
        f'<line x1="262" y1="{cy_leg - 2:.1f}" x2="286" y2="{cy_leg - 2:.1f}" stroke="#e11d48" stroke-width="1.6" stroke-dasharray="4,2"/>'
        f'<line x1="262" y1="{cy_leg + 2:.1f}" x2="286" y2="{cy_leg + 2:.1f}" stroke="#2563eb" stroke-width="1.6" stroke-dasharray="4,2"/>'
        f'<circle cx="293" cy="{cy_leg:.1f}" r="5.5" fill="#3b82f6"/>'
    )
    svg_lines.append(
        f'    <text x="304" y="{cy_leg + 4:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" fill="{title_color}">Salt Bridge (+/-)</text>'
    )
    # Item 3: pi-pi Stacking
    svg_lines.append(
        f'    <line x1="418" y1="{cy_leg - 2.5:.1f}" x2="452" y2="{cy_leg - 2.5:.1f}" stroke="#9333ea" stroke-width="1.8" stroke-dasharray="4,3"/>'
        f'<line x1="418" y1="{cy_leg + 2.5:.1f}" x2="452" y2="{cy_leg + 2.5:.1f}" stroke="#9333ea" stroke-width="1.8" stroke-dasharray="4,3"/>'
    )
    svg_lines.append(
        f'    <text x="460" y="{cy_leg + 4:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" fill="{title_color}">π-π Stacking</text>'
    )
    # Item 4: Hydrophobic Contact
    svg_lines.append(
        f'    <path d="M 555 {cy_leg + 6:.1f} Q 568 {cy_leg - 8:.1f} 581 {cy_leg + 6:.1f}" fill="none" stroke="#16a34a" stroke-width="2.0"/>'
        f'<line x1="560" y1="{cy_leg + 2:.1f}" x2="558" y2="{cy_leg - 4:.1f}" stroke="#16a34a" stroke-width="1.5"/>'
        f'<line x1="568" y1="{cy_leg - 1:.1f}" x2="568" y2="{cy_leg - 7:.1f}" stroke="#16a34a" stroke-width="1.5"/>'
        f'<line x1="576" y1="{cy_leg + 2:.1f}" x2="578" y2="{cy_leg - 4:.1f}" stroke="#16a34a" stroke-width="1.5"/>'
    )
    svg_lines.append(
        f'    <text x="589" y="{cy_leg + 4:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" fill="{title_color}">Hydrophobic Contact</text>'
    )
    # Item 5: Solvent Exposure
    svg_lines.append(
        f'    <circle cx="732" cy="{cy_leg:.1f}" r="8.5" fill="url(#solvent-halo-grad)" stroke="#60a5fa" stroke-width="1.0" stroke-dasharray="2,2"/>'
        f'<text x="746" y="{cy_leg + 4:.1f}" font-family="Segoe UI, Arial, sans-serif" font-size="10.5" fill="{title_color}">Solvent Exposure</text>'
    )
    svg_lines.append("  </g>")

    svg_lines.append("</svg>")
    return "\n".join(svg_lines)


# Friendly alias
build_interaction_diagram_svg = generate_interaction_svg
