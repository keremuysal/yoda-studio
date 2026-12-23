"""Molecular Docking (.pdbqt) parser, covalent bond perception, affinity color mapping,
and receptor-pose contact / hydrogen-bond analysis (Qt-free).

Supports multi-model PDBQT outputs from AutoDock Vina, Smina, GNINA, and AutoDock4.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field

import numpy as np
import pyvista as pv
from scipy.spatial import cKDTree

from .constants import COVALENT_RADII, ELEMENTS, NON_BONDING_ELEMENTS
from .meshing import bond_tubes, sphere_glyphs
from .structure import PDBParser, infer_element

# ---------------------------------------------------------------------------
# AutoDock Atom Type -> Standard Element Symbol Mapping
# ---------------------------------------------------------------------------
AUTODOCK_TYPE_TO_ELEMENT: dict[str, str] = {
    'A': 'C',     # Aromatic carbon
    'C': 'C',     # Aliphatic carbon
    'N': 'N',     # Nitrogen (non-H-bonding)
    'NA': 'N',    # Nitrogen H-bond acceptor
    'NS': 'N',    # Nitrogen H-bond acceptor (spherical)
    'NX': 'N',    # Nitrogen
    'OA': 'O',    # Oxygen H-bond acceptor
    'OS': 'O',    # Oxygen H-bond acceptor (spherical)
    'O': 'O',     # Oxygen
    'OW': 'O',    # Water oxygen
    'W': 'O',     # Water
    'SA': 'S',    # Sulfur H-bond acceptor
    'S': 'S',     # Sulfur
    'HD': 'H',    # Polar hydrogen (H-bond donor)
    'HS': 'H',    # Hydrogen bonded to sulfur
    'H': 'H',     # Non-polar hydrogen
    'P': 'P',     # Phosphorus
    'F': 'F',     # Fluorine
    'CL': 'CL',   # Chlorine
    'BR': 'BR',   # Bromine
    'I': 'I',     # Iodine
    'MG': 'MG',   # Magnesium
    'ZN': 'ZN',   # Zinc
    'FE': 'FE',   # Iron
    'CA': 'CA',   # Calcium
    'MN': 'MN',   # Manganese
    'CU': 'CU',   # Copper
    'CO': 'CO',   # Cobalt
    'NI': 'NI',   # Nickel
    'SE': 'SE',   # Selenium
    'K': 'K',     # Potassium
}

_FLOAT_RE = re.compile(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?')
_TRAILING_TYPE_RE = re.compile(r'([A-Za-z][A-Za-z0-9]*)\s*$')
_VINA_RESULT_RE = re.compile(
    r'REMARK\s+VINA\s+RESULT:\s*([+-]?(?:\d+\.?\d*|\.\d+))'
    r'(?:\s+([+-]?(?:\d+\.?\d*|\.\d+)))?'
    r'(?:\s+([+-]?(?:\d+\.?\d*|\.\d+)))?',
    re.IGNORECASE,
)
_SMINA_AFFINITY_RE = re.compile(
    r'REMARK\s+minimizedAffinity\s+([+-]?(?:\d+\.?\d*|\.\d+))',
    re.IGNORECASE,
)
_AD4_ENERGY_RE = re.compile(
    r'Estimated\s+Free\s+Energy\s+of\s+Binding\s*=\s*([+-]?(?:\d+\.?\d*|\.\d+))',
    re.IGNORECASE,
)


def autodock_type_to_element(autodock_type: str, atom_name: str = "", res_name: str = "") -> str:
    """Resolve an AutoDock atom type (e.g. ``'A'``, ``'OA'``, ``'HD'``, ``'NA'``, ``'SA'``)
    to a chemical element key in ``ELEMENTS``.
    """
    ad_up = (autodock_type or "").strip().upper()
    aname_up = (atom_name or "").strip().upper()
    rname_up = (res_name or "").strip().upper()

    if ad_up == 'NA' and rname_up in ('NA', 'SOD') and aname_up.startswith('NA'):
        return 'NA'
    if ad_up.startswith(('CG', 'G')) and len(ad_up) >= 2 and ad_up[-1].isdigit():
        return 'C'
    if ad_up in AUTODOCK_TYPE_TO_ELEMENT:
        return AUTODOCK_TYPE_TO_ELEMENT[ad_up]
    if ad_up in ELEMENTS and ad_up != 'DEFAULT':
        return ad_up
    return infer_element(atom_name.rjust(4) if len(atom_name) < 4 else atom_name, res_name, is_het=True)


# ---------------------------------------------------------------------------
# Data Model
# ---------------------------------------------------------------------------
@dataclass
class DockingPose:
    """Structured representation of a single molecular docking conformation (pose)."""
    model_index: int
    affinity: float = 0.0
    rmsd_lb: float = 0.0
    rmsd_ub: float = 0.0
    atoms: list[dict] = field(default_factory=list)
    bonds: list[tuple[int, int]] = field(default_factory=list)
    branch_bonds: list[tuple[int, int]] = field(default_factory=list)

    def __post_init__(self):
        self.model_index = int(self.model_index)
        self.affinity = float(self.affinity)
        self.rmsd_lb = float(self.rmsd_lb)
        self.rmsd_ub = float(self.rmsd_ub)
        if self.atoms and not self.bonds:
            self.bonds = find_pose_bonds(self.atoms, self.branch_bonds)

    @property
    def model(self) -> int:
        return self.model_index

    @property
    def delta_g(self) -> float:
        return self.affinity

    @property
    def n_atoms(self) -> int:
        return len(self.atoms)

    def __len__(self) -> int:
        return len(self.atoms)


# ---------------------------------------------------------------------------
# Covalent Bond Perception for PDBQT Ligands
# ---------------------------------------------------------------------------
def find_pose_bonds(
    atoms: list[dict],
    branch_serials: list[tuple[int, int]] | None = None,
    tolerance: float = 0.45,
) -> list[tuple[int, int]]:
    """Determine covalent bonds for a PDBQT ligand pose.

    Combines explicit ``BRANCH s1 s2`` rotatable bond records from the PDBQT torsion
    tree (if present) with distance-based covalent radius perception via
    ``PDBParser.find_bonds(atoms, tolerance=tolerance)``.
    """
    n = len(atoms)
    if n < 2:
        return []

    bond_set: set[tuple[int, int]] = set()

    # 1. Explicit rotatable bonds from BRANCH / ENDBRANCH serial pairs
    if branch_serials:
        serial_to_idx = {int(a.get('serial', idx + 1)): idx for idx, a in enumerate(atoms)}
        for s1, s2 in branch_serials:
            i = serial_to_idx.get(int(s1))
            j = serial_to_idx.get(int(s2))
            if i is not None and j is not None and i != j:
                bond_set.add((min(i, j), max(i, j)))

    # 2. Automatic covalent radius perception for rigid fragments / branchless files
    for i, j in PDBParser.find_bonds(atoms, tolerance=tolerance):
        bond_set.add((min(int(i), int(j)), max(int(i), int(j))))

    return sorted(bond_set)


def build_bond_matrix(
    atoms_or_pose: DockingPose | list[dict],
    bonds: list[tuple[int, int]] | None = None,
) -> np.ndarray:
    """Return an ``(N, N)`` symmetric covalent bond adjacency matrix (uint8)."""
    if isinstance(atoms_or_pose, DockingPose):
        atoms = atoms_or_pose.atoms
        if bonds is None:
            bonds = atoms_or_pose.bonds
    else:
        atoms = atoms_or_pose
    n = len(atoms)
    mat = np.zeros((n, n), dtype=np.uint8)
    if n < 2:
        return mat
    if bonds is None:
        bonds = find_pose_bonds(atoms)
    for i, j in bonds:
        if 0 <= i < n and 0 <= j < n and i != j:
            mat[i, j] = 1
            mat[j, i] = 1
    return mat


# ---------------------------------------------------------------------------
# PDBQT Atom & File Parser
# ---------------------------------------------------------------------------
def _safe_float(val: str) -> float | None:
    try:
        return float(val)
    except (TypeError, ValueError):
        return None


def _parse_tail_charge_and_type(
    line: str,
    tail: str,
    raw_name: str,
    res_name: str,
) -> tuple[float, float, float, str]:
    """Extract ``(occupancy, bfactor, partial_charge, autodock_type)`` from the end of a PDBQT atom line."""
    occ = 1.0
    bfactor = 0.0
    partial_charge = 0.0
    autodock_type = ""

    tail_stripped = tail.strip()
    m_type = _TRAILING_TYPE_RE.search(tail_stripped)
    if m_type:
        autodock_type = m_type.group(1).strip()
        num_part = tail_stripped[:m_type.start()].strip()
    else:
        num_part = tail_stripped

    # Try strict PDBQT column slices first when available (cols 55-60, 61-66, 67-76)
    fixed_ok = False
    if len(line) >= 76:
        c_occ = _safe_float(line[54:60])
        c_b = _safe_float(line[60:66])
        c_q = _safe_float(line[66:76])
        if c_q is not None and (c_occ is not None or c_b is not None):
            occ = 1.0 if c_occ is None else c_occ
            bfactor = 0.0 if c_b is None else c_b
            partial_charge = c_q
            if not autodock_type and len(line) > 76:
                autodock_type = line[76:].strip()
            fixed_ok = True

    if not fixed_ok:
        nums = [float(x) for x in _FLOAT_RE.findall(num_part)]
        if len(nums) >= 3:
            occ, bfactor, partial_charge = nums[0], nums[1], nums[-1]
        elif len(nums) == 2:
            occ, partial_charge = nums[0], nums[1]
        elif len(nums) == 1:
            partial_charge = nums[0]

    if not autodock_type:
        autodock_type = autodock_type_to_element("", raw_name.strip(), res_name)

    return float(occ), float(bfactor), float(partial_charge), str(autodock_type)


def _parse_pdbqt_atom_line(line: str, model_index: int, fallback_serial: int) -> dict | None:
    """Parse a single PDBQT ``ATOM`` or ``HETATM`` record into an atom dictionary."""
    rec = line[0:6].strip().upper()
    if rec not in ("ATOM", "HETATM"):
        return None

    x = _safe_float(line[30:38]) if len(line) >= 54 else None
    y = _safe_float(line[38:46]) if len(line) >= 54 else None
    z = _safe_float(line[46:54]) if len(line) >= 54 else None

    if x is not None and y is not None and z is not None:
        try:
            serial = int(line[6:11].strip())
        except ValueError:
            serial = fallback_serial
        raw_name = line[12:16]
        name = raw_name.strip().upper() or "UNK"
        res_name = line[17:20].strip().upper() or "LIG"
        chain = line[21:22].strip() or "L"
        try:
            resi = int(line[22:26].strip() or "1")
        except ValueError:
            resi = 1
        icode = line[26:27].strip()
        occ, bfactor, partial_charge, autodock_type = _parse_tail_charge_and_type(
            line, line[54:], raw_name, res_name
        )
    else:
        # Fallback for whitespace-delimited synthetic PDBQT lines
        tokens = line.split()
        if len(tokens) < 7:
            return None
        try:
            serial = int(tokens[1])
        except ValueError:
            serial = fallback_serial
        name = tokens[2].strip().upper()
        res_name = tokens[3].strip().upper()
        # Determine whether token[4] is chain identifier or residue number
        idx_coord = 5
        chain = "L"
        resi = 1
        if len(tokens[4]) == 1 and tokens[4].isalpha() and len(tokens) >= 9:
            chain = tokens[4]
            try:
                resi = int(tokens[5])
                idx_coord = 6
            except ValueError:
                idx_coord = 5
        else:
            try:
                resi = int(tokens[4])
                idx_coord = 5
            except ValueError:
                chain = tokens[4]
                idx_coord = 5
        if len(tokens) < idx_coord + 3:
            return None
        x = _safe_float(tokens[idx_coord])
        y = _safe_float(tokens[idx_coord + 1])
        z = _safe_float(tokens[idx_coord + 2])
        if x is None or y is None or z is None:
            return None
        icode = ""
        tail_str = " ".join(tokens[idx_coord + 3:])
        occ, bfactor, partial_charge, autodock_type = _parse_tail_charge_and_type(
            "", tail_str, name, res_name
        )

    elem = autodock_type_to_element(autodock_type, name, res_name)
    return {
        'is_het': True,
        'name': name,
        'is_ca': False,
        'res_name': res_name,
        'chain': chain,
        'resi': resi,
        'icode': icode,
        'x': float(x),
        'y': float(y),
        'z': float(z),
        'elem': elem,
        'bfactor': float(bfactor),
        'occupancy': float(occ),
        'partial_charge': float(partial_charge),
        'autodock_type': str(autodock_type),
        'category': 'organic',
        'model': int(model_index),
        'serial': int(serial),
        'ss': 'C',
        'is_nucleic': False,
    }


def parse_pdbqt_text(pdbqt_text: str) -> list[DockingPose]:
    """Parse a single-model or multi-model ``.pdbqt`` string into a list of :class:`DockingPose`."""
    if not pdbqt_text or not pdbqt_text.strip():
        return []

    poses: list[DockingPose] = []
    in_model = False
    current_model_idx = 1
    current_affinity: float | None = None
    current_rmsd_lb: float = 0.0
    current_rmsd_ub: float = 0.0
    current_atoms: list[dict] = []
    current_branches: list[tuple[int, int]] = []

    def _flush_model():
        nonlocal current_affinity, current_rmsd_lb, current_rmsd_ub, current_atoms, current_branches
        if not current_atoms:
            return
        aff = 0.0 if current_affinity is None else float(current_affinity)
        bonds = find_pose_bonds(current_atoms, current_branches)
        poses.append(
            DockingPose(
                model_index=current_model_idx,
                affinity=aff,
                rmsd_lb=float(current_rmsd_lb),
                rmsd_ub=float(current_rmsd_ub),
                atoms=current_atoms,
                bonds=bonds,
                branch_bonds=list(current_branches),
            )
        )
        current_affinity = None
        current_rmsd_lb = 0.0
        current_rmsd_ub = 0.0
        current_atoms = []
        current_branches = []

    for raw_line in pdbqt_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        rec = raw_line[0:6].strip().upper()

        if rec == "MODEL":
            if current_atoms:
                _flush_model()
            in_model = True
            rest = raw_line[6:].strip()
            try:
                current_model_idx = int(rest.split()[0]) if rest else (len(poses) + 1)
            except ValueError:
                current_model_idx = len(poses) + 1
            continue

        if rec == "ENDMDL":
            _flush_model()
            in_model = False
            current_model_idx = len(poses) + 1
            continue

        if rec in ("REMARK", "USER"):
            m_vina = _VINA_RESULT_RE.search(raw_line)
            if m_vina:
                current_affinity = float(m_vina.group(1))
                current_rmsd_lb = float(m_vina.group(2)) if m_vina.group(2) is not None else 0.0
                current_rmsd_ub = float(m_vina.group(3)) if m_vina.group(3) is not None else 0.0
                continue
            if current_affinity is None:
                m_smina = _SMINA_AFFINITY_RE.search(raw_line)
                if m_smina:
                    current_affinity = float(m_smina.group(1))
                    continue
                m_ad4 = _AD4_ENERGY_RE.search(raw_line)
                if m_ad4:
                    current_affinity = float(m_ad4.group(1))
                    continue
            continue

        if line.upper().startswith(("BRANCH", "ENDBRANCH")):
            parts = line.split()
            if len(parts) >= 3:
                try:
                    s1, s2 = int(parts[1]), int(parts[2])
                    pair = (min(s1, s2), max(s1, s2))
                    if pair not in current_branches:
                        current_branches.append(pair)
                except ValueError:
                    pass
            continue

        if rec in ("ATOM", "HETATM"):
            atom = _parse_pdbqt_atom_line(raw_line, current_model_idx, len(current_atoms) + 1)
            if atom is not None:
                current_atoms.append(atom)

    # Flush trailing atoms for single-model PDBQT files without ENDMDL
    if current_atoms:
        _flush_model()

    return poses


def parse_pdbqt_file(filepath: str) -> list[DockingPose]:
    """Read and parse a ``.pdbqt`` file from disk."""
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        return parse_pdbqt_text(f.read())


def parse_pdbqt(text_or_path: str) -> list[DockingPose]:
    """Parse PDBQT content from either a file path or a raw PDBQT string."""
    if (
        isinstance(text_or_path, str)
        and "\n" not in text_or_path
        and "\r" not in text_or_path
        and os.path.isfile(text_or_path)
    ):
        return parse_pdbqt_file(text_or_path)
    return parse_pdbqt_text(text_or_path)


class PDBQTParser:
    """Object-oriented facade for PDBQT parsing and covalent bond perception."""

    @staticmethod
    def parse_text(pdbqt_text: str) -> list[DockingPose]:
        return parse_pdbqt_text(pdbqt_text)

    @staticmethod
    def parse_file(filepath: str) -> list[DockingPose]:
        return parse_pdbqt_file(filepath)

    @staticmethod
    def parse(text_or_path: str) -> list[DockingPose]:
        return parse_pdbqt(text_or_path)

    @staticmethod
    def find_bonds(
        atoms: list[dict],
        branch_serials: list[tuple[int, int]] | None = None,
        tolerance: float = 0.45,
    ) -> list[tuple[int, int]]:
        return find_pose_bonds(atoms, branch_serials=branch_serials, tolerance=tolerance)


# ---------------------------------------------------------------------------
# Affinity Color Scale & 3D Stick Mesh Builder
# ---------------------------------------------------------------------------
def affinity_to_rgb(
    affinity: float,
    best_affinity: float,
    worst_affinity: float,
) -> tuple[float, float, float]:
    """Map a binding affinity (kcal/mol) onto the green -> yellow -> red color scale.

    * ``best_affinity`` (most negative ΔG): Dark Green ``(0.06, 0.65, 0.31)``
    * Midpoint: Yellow ``(0.95, 0.80, 0.12)``
    * ``worst_affinity`` (least negative ΔG): Red ``(0.92, 0.22, 0.22)``
    """
    c_green = np.array([0.06, 0.65, 0.31], dtype=float)
    c_yellow = np.array([0.95, 0.80, 0.12], dtype=float)
    c_red = np.array([0.92, 0.22, 0.22], dtype=float)

    span = float(worst_affinity - best_affinity)
    if abs(span) < 1e-6:
        return (float(c_green[0]), float(c_green[1]), float(c_green[2]))

    t = float(np.clip((affinity - best_affinity) / span, 0.0, 1.0))
    if t <= 0.5:
        u = t * 2.0
        rgb = (1.0 - u) * c_green + u * c_yellow
    else:
        u = (t - 0.5) * 2.0
        rgb = (1.0 - u) * c_yellow + u * c_red
    return (float(rgb[0]), float(rgb[1]), float(rgb[2]))


def compute_pose_colors(poses: list[DockingPose]) -> list[tuple[float, float, float]]:
    """Return an ``(r, g, b)`` tuple in ``[0, 1]`` for each pose in ``poses``."""
    if not poses:
        return []
    affs = [p.affinity for p in poses]
    best = min(affs)
    worst = max(affs)
    return [affinity_to_rgb(p.affinity, best, worst) for p in poses]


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


# ---------------------------------------------------------------------------
# Receptor-Pose Binding Pocket & Hydrogen-Bond Contact Analysis
# ---------------------------------------------------------------------------
def analyze_pose_contacts(
    receptor_atoms: list[dict],
    poses: DockingPose | list[DockingPose],
    pocket_cutoff: float = 4.5,
    hbond_cutoff: float = 3.5,
) -> dict:
    """Compute binding-pocket residues and intermolecular hydrogen bonds between
    ``receptor_atoms`` and one or more active ``DockingPose`` conformations.

    Returns a dictionary containing:
    - ``pocket_atom_indices``: ``set[int]`` of atom indices in ``receptor_atoms`` belonging
      to all polymer residues within ``pocket_cutoff`` Å of any active pose atom.
    - ``pocket_residues``: ``list[dict]`` sorted by minimum contact distance.
    - ``hbonds``: ``list[dict]`` of intermolecular hydrogen bonds between receptor and pose.
    """
    if isinstance(poses, DockingPose):
        pose_list = [poses]
    else:
        pose_list = list(poses)

    pose_atoms_all: list[tuple[int, dict]] = []
    for p in pose_list:
        for a in p.atoms:
            pose_atoms_all.append((p.model_index, a))

    if not receptor_atoms or not pose_atoms_all:
        return {
            'pocket_atom_indices': set(),
            'pocket_residues': [],
            'hbonds': [],
        }

    # Filter receptor polymer atoms (or all non-solvent receptor atoms if no polymer)
    poly_indices = [i for i, a in enumerate(receptor_atoms) if a.get('category') == 'polymer']
    if not poly_indices:
        poly_indices = [i for i, a in enumerate(receptor_atoms) if a.get('category') != 'solvent']
    if not poly_indices:
        return {
            'pocket_atom_indices': set(),
            'pocket_residues': [],
            'hbonds': [],
        }

    rec_coords = np.array(
        [[receptor_atoms[i]['x'], receptor_atoms[i]['y'], receptor_atoms[i]['z']] for i in poly_indices],
        dtype=float,
    )
    lig_coords = np.array(
        [[a['x'], a['y'], a['z']] for _, a in pose_atoms_all],
        dtype=float,
    )

    lig_tree = cKDTree(lig_coords)
    dists, _ = lig_tree.query(rec_coords, k=1)
    hit_mask = np.nonzero(dists <= float(pocket_cutoff))[0]

    pocket_res_dist: dict[tuple[str, int, str, str], float] = {}
    for hit_i in hit_mask:
        atom_idx = poly_indices[int(hit_i)]
        ra = receptor_atoms[atom_idx]
        rkey = (
            ra.get('chain') or 'A',
            int(ra.get('resi', 0)),
            ra.get('icode', '') or '',
            ra.get('res_name', 'UNK'),
        )
        d_val = float(dists[int(hit_i)])
        if rkey not in pocket_res_dist or d_val < pocket_res_dist[rkey]:
            pocket_res_dist[rkey] = d_val

    pocket_keys = {(k[0], k[1], k[2]) for k in pocket_res_dist}
    pocket_atom_indices: set[int] = set()
    for idx in poly_indices:
        ra = receptor_atoms[idx]
        rk = (ra.get('chain') or 'A', int(ra.get('resi', 0)), ra.get('icode', '') or '')
        if rk in pocket_keys:
            pocket_atom_indices.add(idx)

    pocket_residues = [
        {
            'chain': k[0],
            'resi': k[1],
            'icode': k[2],
            'res_name': k[3],
            'min_dist': round(pocket_res_dist[k], 2),
        }
        for k in sorted(pocket_res_dist, key=lambda x: (pocket_res_dist[x], x[0], x[1]))
    ]

    # Intermolecular hydrogen bonds between receptor polar atoms and pose polar atoms
    rec_polar = [
        (idx, receptor_atoms[idx])
        for idx in poly_indices
        if receptor_atoms[idx].get('elem') in ('N', 'O', 'S', 'F')
    ]
    lig_polar = [
        (m_idx, a)
        for m_idx, a in pose_atoms_all
        if a.get('elem') in ('N', 'O', 'S', 'F')
        or str(a.get('autodock_type', '')).upper() in ('OA', 'NA', 'SA', 'HD', 'N', 'O', 'S', 'F')
    ]

    hbonds: list[dict] = []
    if rec_polar and lig_polar:
        rp_coords = np.array([[a['x'], a['y'], a['z']] for _, a in rec_polar], dtype=float)
        lp_coords = np.array([[a['x'], a['y'], a['z']] for _, a in lig_polar], dtype=float)
        lp_tree = cKDTree(lp_coords)

        for i_r, (rec_idx, ra) in enumerate(rec_polar):
            neighbors = lp_tree.query_ball_point(rp_coords[i_r], r=float(hbond_cutoff))
            for i_l in neighbors:
                m_idx, la = lig_polar[int(i_l)]
                d = float(np.linalg.norm(rp_coords[i_r] - lp_coords[int(i_l)]))
                is_hd = (
                    la.get('elem') == 'H'
                    or str(la.get('autodock_type', '')).upper() == 'HD'
                )
                min_d = 1.5 if is_hd else 2.1
                max_d = min(2.6, float(hbond_cutoff)) if is_hd else float(hbond_cutoff)
                if min_d <= d <= max_d:
                    hbonds.append({
                        'type': 'hbond',
                        'distance': round(d, 2),
                        'pose_model': int(m_idx),
                        'receptor_atom_index': int(rec_idx),
                        'receptor_atom': ra,
                        'pose_atom': la,
                        'atom1': ra,
                        'atom2': la,
                        'chain': ra.get('chain') or 'A',
                        'resi': int(ra.get('resi', 0)),
                        'res_name': ra.get('res_name', 'UNK'),
                        'receptor_atom_name': ra.get('name', ''),
                        'pose_atom_name': la.get('name', ''),
                    })

        hbonds.sort(key=lambda x: (x['distance'], x['pose_model'], x['resi']))

    return {
        'pocket_atom_indices': pocket_atom_indices,
        'pocket_residues': pocket_residues,
        'hbonds': hbonds,
    }
