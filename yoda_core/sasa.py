"""Solvent-Accessible Surface Area (SASA) and Relative SASA (RSA) engine for Yoda Studio.

Implements the Shrake-Rupley numerical sphere integration algorithm using a Fibonacci
(Golden Spiral) spherical lattice and ``scipy.spatial.cKDTree`` spatial indexing for
O(N log N) neighbour queries. Pure Python / NumPy / SciPy (Qt-free).
"""
from __future__ import annotations

from functools import lru_cache
import numpy as np
from scipy.spatial import cKDTree

from .constants import ELEMENTS, WATER_RESIDUES

# Water molecule probe radius in Angstroms (Shrake & Rupley, 1973)
PROBE_RADIUS: float = 1.4

# Default number of Fibonacci sphere test points per atom (92 or 256 recommended)
DEFAULT_N_POINTS: int = 92

# Theoretical maximum Solvent-Accessible Surface Area (MaxSASA, Angstrom^2) for
# Gly-X-Gly tripeptides (Tien et al., 2013, PLOS ONE 8(11): e80635).
MAX_SASA: dict[str, float] = {
    'ALA': 129.0,
    'ARG': 274.0,
    'ASN': 195.0,
    'ASP': 193.0,
    'CYS': 167.0,
    'GLN': 225.0,
    'GLU': 223.0,
    'GLY': 104.0,
    'HIS': 224.0,
    'ILE': 197.0,
    'LEU': 201.0,
    'LYS': 236.0,
    'MET': 224.0,
    'PHE': 240.0,
    'PRO': 159.0,
    'SER': 155.0,
    'THR': 172.0,
    'TRP': 285.0,
    'TYR': 263.0,
    'VAL': 174.0,
    # Common protonation / chemical modification variants
    'HID': 224.0, 'HIE': 224.0, 'HIP': 224.0,
    'CYX': 167.0, 'CYM': 167.0,
    'ASH': 193.0, 'GLH': 223.0, 'LYN': 236.0,
    'MSE': 224.0, 'SEC': 167.0, 'PYL': 250.0,
    # Nucleic acid nucleotides (approximate reference MaxSASA)
    'A': 400.0, 'C': 370.0, 'G': 410.0, 'U': 370.0, 'T': 385.0,
    'DA': 380.0, 'DC': 350.0, 'DG': 390.0, 'DT': 365.0, 'DU': 350.0,
    'ADE': 400.0, 'CYT': 370.0, 'GUA': 410.0, 'URA': 370.0, 'THY': 385.0,
    'DEFAULT': 200.0,
}

# Colour bins for RSA 3D visualisation:
#   RSA >= 50% : Highly Exposed (Cyan / Light Blue)
#   20% <= RSA < 50% : Partially Exposed (Golden Yellow)
#   RSA < 20% : Buried / Hydrophobic Core (Warm Orange / Amber)
RSA_BINS = [
    (50.0, (0.133, 0.827, 0.933)),   # >= 50% Highly Exposed  (#22d3ee cyan)
    (20.0, (0.933, 0.776, 0.220)),   # 20-50% Partially Exp.  (#eec638 yellow-gold)
    (-1e9, (0.961, 0.549, 0.086)),   # < 20%  Buried Core     (#f58c16 orange-amber)
]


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


def fibonacci_sphere(n_points: int = DEFAULT_N_POINTS) -> np.ndarray:
    """Return ``(n_points, 3)`` uniformly distributed unit vectors on the sphere."""
    return _cached_fibonacci_sphere(int(n_points)).copy()


def classify_rsa(rsa: float) -> str:
    """Classify relative solvent accessibility (RSA %) into standard structural classes.

    - ``rsa < 20.0``       -> ``'buried'``
    - ``20.0 <= rsa < 50`` -> ``'partially_exposed'``
    - ``rsa >= 50.0``      -> ``'highly_exposed'``
    """
    if rsa < 20.0:
        return 'buried'
    if rsa < 50.0:
        return 'partially_exposed'
    return 'highly_exposed'


def classify_rsa_label(rsa: float, lang: str = 'en') -> str:
    """Return human-readable label for an RSA percentage value."""
    cls = classify_rsa(rsa)
    if lang == 'tr':
        return {
            'buried': 'Gömülü (Hidrofobik Çekirdek)',
            'partially_exposed': 'Orta Derecede Erişilebilir',
            'highly_exposed': 'Yüksek Derecede Suya Açık',
        }[cls]
    return {
        'buried': 'Buried (Hydrophobic Core)',
        'partially_exposed': 'Partially Exposed',
        'highly_exposed': 'Highly Exposed',
    }[cls]


def _atom_vdw_radius(atom: dict) -> float:
    """Lookup van der Waals radius (Angstrom) for an atom dictionary."""
    elem = (atom.get('elem') or '').strip().upper()
    if not elem:
        name = (atom.get('name') or 'C').strip().upper()
        elem = name[0] if name else 'C'
    return float(ELEMENTS.get(elem, ELEMENTS['DEFAULT'])['vdw'])


def _is_solvent_atom(atom: dict) -> bool:
    """Return True if the atom belongs to bulk water / solvent."""
    if atom.get('category') == 'solvent':
        return True
    res_name = (atom.get('res_name') or '').strip().upper()
    return res_name in WATER_RESIDUES


def compute_atomic_sasa(
    atoms: list[dict],
    probe_radius: float = PROBE_RADIUS,
    n_points: int = DEFAULT_N_POINTS,
    ignore_solvent: bool = True,
) -> np.ndarray:
    """Compute per-atom Solvent-Accessible Surface Area (Angstrom^2) via Shrake-Rupley.

    Parameters
    ----------
    atoms : list[dict]
        List of atom dictionaries containing ``x``, ``y``, ``z`` and ``elem``.
    probe_radius : float, optional
        Water probe radius in Angstroms (default: 1.4 A).
    n_points : int, optional
        Number of Fibonacci sphere test points per atom (default: 92; 256 for high precision).
    ignore_solvent : bool, optional
        If True (default), bulk solvent atoms (HOH/WAT) are excluded from occluding
        solute atoms and receive 0.0 SASA.

    Returns
    -------
    np.ndarray
        1D float64 array of shape ``(len(atoms),)`` with atomic SASA in Angstrom^2.
    """
    n_total = len(atoms)
    if n_total == 0:
        return np.zeros(0, dtype=np.float64)

    probe = float(probe_radius)
    unit_sphere = _cached_fibonacci_sphere(int(n_points))
    n_pts_f = float(len(unit_sphere))
    four_pi = 4.0 * np.pi

    sasa_out = np.zeros(n_total, dtype=np.float64)

    # Group active indices by model so multi-model structures never cross-occlude
    by_model: dict[int, list[int]] = {}
    for idx, a in enumerate(atoms):
        if ignore_solvent and _is_solvent_atom(a):
            continue
        m = int(a.get('model', 1))
        by_model.setdefault(m, []).append(idx)

    for model_indices in by_model.values():
        m_count = len(model_indices)
        if m_count == 0:
            continue

        coords = np.array(
            [[float(atoms[i]['x']), float(atoms[i]['y']), float(atoms[i]['z'])] for i in model_indices],
            dtype=np.float64,
        )
        r_vdw = np.array([_atom_vdw_radius(atoms[i]) for i in model_indices], dtype=np.float64)
        r_tot = r_vdw + probe
        r_tot_sq = r_tot * r_tot
        sphere_areas = four_pi * r_tot_sq

        if m_count == 1:
            sasa_out[model_indices[0]] = sphere_areas[0]
            continue

        # cKDTree spatial indexing: max possible overlap distance is 2 * (R_max + R_probe)
        max_search_radius = float(2.0 * np.max(r_tot))
        tree = cKDTree(coords)
        pairs = tree.query_pairs(r=max_search_radius, output_type='ndarray')

        # Build exact overlapping neighbour lists per atom
        neighbours: list[list[int]] = [[] for _ in range(m_count)]
        if len(pairs) > 0:
            p_i = pairs[:, 0]
            p_j = pairs[:, 1]
            diff = coords[p_i] - coords[p_j]
            dist_sq = np.einsum('ij,ij->i', diff, diff)
            sum_r = r_tot[p_i] + r_tot[p_j]
            valid = (dist_sq < sum_r * sum_r) & (dist_sq > 1e-12)
            for i_loc, j_loc in zip(p_i[valid], p_j[valid]):
                ii = int(i_loc)
                jj = int(j_loc)
                neighbours[ii].append(jj)
                neighbours[jj].append(ii)

        for loc_i in range(m_count):
            nbs = neighbours[loc_i]
            if not nbs:
                sasa_out[model_indices[loc_i]] = sphere_areas[loc_i]
                continue

            nb_idx = np.asarray(nbs, dtype=np.intp)
            nb_coords = coords[nb_idx]          # (K, 3)
            nb_r_sq = r_tot_sq[nb_idx]          # (K,)

            # Test points on expanded sphere of atom loc_i: (N_pts, 3)
            test_pts = coords[loc_i] + r_tot[loc_i] * unit_sphere

            # Squared distance from each test point to each neighbour: (N_pts, K)
            delta = test_pts[:, None, :] - nb_coords[None, :, :]
            d_sq = np.einsum('ijk,ijk->ij', delta, delta)
            buried_mask = np.any(d_sq < nb_r_sq[None, :], axis=1)
            n_accessible = int(len(unit_sphere) - np.count_nonzero(buried_mask))
            sasa_out[model_indices[loc_i]] = sphere_areas[loc_i] * (n_accessible / n_pts_f)

    return sasa_out


def compute_residue_sasa(
    atoms: list[dict],
    atomic_sasa: np.ndarray | None = None,
    probe_radius: float = PROBE_RADIUS,
    n_points: int = DEFAULT_N_POINTS,
    ignore_solvent: bool = True,
) -> list[dict]:
    """Aggregate atomic SASA to the residue level and compute RSA (%) and exposure class.

    Evaluates residues in the first model (consistent with ``analyze_structure``).
    """
    if not atoms:
        return []

    if atomic_sasa is None:
        atomic_sasa = compute_atomic_sasa(
            atoms, probe_radius=probe_radius, n_points=n_points, ignore_solvent=ignore_solvent
        )

    first_model = atoms[0].get('model', 1)
    residue_groups: dict[tuple, dict] = {}

    for idx, a in enumerate(atoms):
        if a.get('model', 1) != first_model:
            continue
        if ignore_solvent and _is_solvent_atom(a):
            continue
        cat = a.get('category', 'polymer')
        # Focus residue table on polymer residues (or all non-solvent residues if no category)
        if cat not in ('polymer', None, ''):
            continue

        ch = a.get('chain') or 'A'
        resi = int(a.get('resi', 1))
        icode = a.get('icode', '') or ''
        rname = (a.get('res_name') or 'ALA').strip().upper()
        key = (ch, resi, icode, rname)

        rec = residue_groups.get(key)
        if rec is None:
            rec = {
                'chain': ch,
                'resi': resi,
                'icode': icode,
                'res_name': rname,
                'sasa': 0.0,
                'polar_sasa': 0.0,
                'apolar_sasa': 0.0,
                'backbone_sasa': 0.0,
                'sidechain_sasa': 0.0,
                'n_atoms': 0,
                'atom_indices': [],
            }
            residue_groups[key] = rec

        val = float(atomic_sasa[idx])
        elem = (a.get('elem') or '').strip().upper()
        aname = (a.get('name') or '').strip().upper()

        rec['sasa'] += val
        if elem in ('N', 'O'):
            rec['polar_sasa'] += val
        elif elem in ('C', 'S'):
            rec['apolar_sasa'] += val

        if aname in ('N', 'CA', 'C', 'O', 'OXT', 'H', 'HA'):
            rec['backbone_sasa'] += val
        else:
            rec['sidechain_sasa'] += val

        rec['n_atoms'] += 1
        rec['atom_indices'].append(idx)

    results = []
    for key, rec in residue_groups.items():
        rname = rec['res_name']
        max_sasa = float(MAX_SASA.get(rname, MAX_SASA['DEFAULT']))
        sasa_val = rec['sasa']
        rsa_val = (sasa_val / max_sasa) * 100.0 if max_sasa > 0 else 0.0
        cls_code = classify_rsa(rsa_val)
        results.append({
            'chain': rec['chain'],
            'resi': rec['resi'],
            'icode': rec['icode'],
            'res_name': rname,
            'sasa': round(sasa_val, 2),
            'max_sasa': max_sasa,
            'rsa': round(rsa_val, 2),
            'class': cls_code,
            'label': classify_rsa_label(rsa_val, 'en'),
            'label_tr': classify_rsa_label(rsa_val, 'tr'),
            'polar_sasa': round(rec['polar_sasa'], 2),
            'apolar_sasa': round(rec['apolar_sasa'], 2),
            'backbone_sasa': round(rec['backbone_sasa'], 2),
            'sidechain_sasa': round(rec['sidechain_sasa'], 2),
            'n_atoms': rec['n_atoms'],
            'atom_indices': rec['atom_indices'],
        })

    return results


def compute_sasa(
    atoms: list[dict],
    probe_radius: float = PROBE_RADIUS,
    n_points: int = DEFAULT_N_POINTS,
    ignore_solvent: bool = True,
) -> dict:
    """Compute complete atomic and residue-level SASA & RSA metrics for ``atoms``.

    Returns a dictionary containing:
    - ``atomic_sasa``: np.ndarray of per-atom SASA (Angstrom^2)
    - ``atom_rsa``: np.ndarray of per-atom RSA (%)
    - ``total_sasa``: float (Angstrom^2, first model)
    - ``polar_sasa``: float (Angstrom^2 for N, O)
    - ``apolar_sasa``: float (Angstrom^2 for C, S)
    - ``other_sasa``: float (Angstrom^2 for other elements)
    - ``polar_pct``: float (% of total SASA)
    - ``apolar_pct``: float (% of total SASA)
    - ``residues``: list[dict] of per-residue SASA & RSA records
    - ``most_exposed``: top 10 residues with highest RSA
    - ``most_buried``: top 10 residues with lowest RSA
    - ``counts_by_class``: dict with counts of ``buried``, ``partially_exposed``, ``highly_exposed``
    """
    if not atoms:
        return {
            'atomic_sasa': np.zeros(0, dtype=np.float64),
            'atom_rsa': np.zeros(0, dtype=np.float64),
            'total_sasa': 0.0,
            'polar_sasa': 0.0,
            'apolar_sasa': 0.0,
            'other_sasa': 0.0,
            'polar_pct': 0.0,
            'apolar_pct': 0.0,
            'residues': [],
            'most_exposed': [],
            'most_buried': [],
            'counts_by_class': {'buried': 0, 'partially_exposed': 0, 'highly_exposed': 0},
        }

    atomic_sasa = compute_atomic_sasa(
        atoms, probe_radius=probe_radius, n_points=n_points, ignore_solvent=ignore_solvent
    )
    residues = compute_residue_sasa(
        atoms,
        atomic_sasa=atomic_sasa,
        probe_radius=probe_radius,
        n_points=n_points,
        ignore_solvent=ignore_solvent,
    )

    first_model = atoms[0].get('model', 1)
    total_sasa = 0.0
    polar_sasa = 0.0
    apolar_sasa = 0.0
    other_sasa = 0.0

    for idx, a in enumerate(atoms):
        if a.get('model', 1) != first_model:
            continue
        if ignore_solvent and _is_solvent_atom(a):
            continue
        val = float(atomic_sasa[idx])
        total_sasa += val
        elem = (a.get('elem') or '').strip().upper()
        if elem in ('N', 'O'):
            polar_sasa += val
        elif elem in ('C', 'S'):
            apolar_sasa += val
        else:
            other_sasa += val

    polar_pct = round(100.0 * polar_sasa / total_sasa, 1) if total_sasa > 1e-8 else 0.0
    apolar_pct = round(100.0 * apolar_sasa / total_sasa, 1) if total_sasa > 1e-8 else 0.0

    # Map residue RSA back to atoms; for non-polymer atoms use atomic relative accessibility
    atom_rsa = np.zeros(len(atoms), dtype=np.float64)
    res_rsa_by_key: dict[tuple, float] = {}
    for r in residues:
        res_rsa_by_key[(r['chain'], r['resi'], r['icode'], r['res_name'])] = float(r['rsa'])

    probe = float(probe_radius)
    for idx, a in enumerate(atoms):
        ch = a.get('chain') or 'A'
        resi = int(a.get('resi', 1))
        icode = a.get('icode', '') or ''
        rname = (a.get('res_name') or 'ALA').strip().upper()
        key = (ch, resi, icode, rname)
        if key in res_rsa_by_key:
            atom_rsa[idx] = res_rsa_by_key[key]
        else:
            r_tot = _atom_vdw_radius(a) + probe
            max_atom_area = 4.0 * np.pi * (r_tot ** 2)
            atom_rsa[idx] = (float(atomic_sasa[idx]) / max_atom_area) * 100.0 if max_atom_area > 0 else 0.0

    counts = {'buried': 0, 'partially_exposed': 0, 'highly_exposed': 0}
    for r in residues:
        counts[r['class']] = counts.get(r['class'], 0) + 1

    sorted_exposed = sorted(residues, key=lambda r: (-r['rsa'], -r['sasa'], r['chain'], r['resi']))
    sorted_buried = sorted(residues, key=lambda r: (r['rsa'], r['sasa'], r['chain'], r['resi']))

    return {
        'atomic_sasa': atomic_sasa,
        'atom_rsa': atom_rsa,
        'total_sasa': round(total_sasa, 2),
        'polar_sasa': round(polar_sasa, 2),
        'apolar_sasa': round(apolar_sasa, 2),
        'other_sasa': round(other_sasa, 2),
        'polar_pct': polar_pct,
        'apolar_pct': apolar_pct,
        'residues': residues,
        'most_exposed': sorted_exposed[:10],
        'most_buried': sorted_buried[:10],
        'counts_by_class': counts,
    }


def rsa_to_rgb01(rsa_values: np.ndarray) -> np.ndarray:
    """Map RSA percentages (0..100) to float RGB colours in [0, 1].

    - Buried (RSA < 20%): warm orange / amber (#f58c16 -> #eab308)
    - Partially exposed (20% <= RSA < 50%): yellow-gold transition (#eab308 -> #38bdf8)
    - Highly exposed (RSA >= 50%): bright cyan / light blue (#22d3ee -> #06b6d4)
    """
    rsa = np.asarray(rsa_values, dtype=np.float64).reshape(-1)
    n = len(rsa)
    if n == 0:
        return np.zeros((0, 3), dtype=np.float64)

    out = np.empty((n, 3), dtype=np.float64)
    c_buried = np.array([0.961, 0.549, 0.086], dtype=np.float64)   # Orange / Amber
    c_mid = np.array([0.933, 0.776, 0.220], dtype=np.float64)      # Yellow / Gold
    c_exposed = np.array([0.133, 0.827, 0.933], dtype=np.float64)  # Cyan / Light Blue

    for i, val in enumerate(rsa):
        if val < 20.0:
            t = float(np.clip(val / 20.0, 0.0, 1.0))
            out[i] = (1.0 - 0.35 * t) * c_buried + (0.35 * t) * c_mid
        elif val < 50.0:
            t = float(np.clip((val - 20.0) / 30.0, 0.0, 1.0))
            out[i] = (1.0 - t) * c_mid + t * c_exposed
        else:
            out[i] = c_exposed
    return np.clip(out, 0.0, 1.0)


def rsa_to_rgb(rsa_values: np.ndarray) -> np.ndarray:
    """Map RSA percentages to uint8 RGB array of shape ``(N, 3)``."""
    return (rsa_to_rgb01(rsa_values) * 255.0).round().astype(np.uint8)


def sasa_atom_colors(
    atoms: list[dict],
    probe_radius: float = PROBE_RADIUS,
    n_points: int = DEFAULT_N_POINTS,
) -> np.ndarray:
    """Compute per-atom float RGB colours in [0, 1] based on residue RSA."""
    if not atoms:
        return np.zeros((0, 3), dtype=np.float64)
    info = compute_sasa(atoms, probe_radius=probe_radius, n_points=n_points)
    return rsa_to_rgb01(info['atom_rsa'])
