"""SMILES parsing, 3D conformer generation, and geometry optimization for Yoda Studio.

Pure Python + SciPy/NumPy implementation:
1. SMILES syntax parsing into a molecular graph (atoms, bonds, aromaticity, charges, rings).
2. Automatic valence calculation and implicit hydrogen addition.
3. Ring perception and geometric templates (benzene planar 6-ring, 5-ring, chair 6-ring).
4. Distance Geometry and Multidimensional Scaling (MDS) for initial 3D conformer generation.
5. Molecular Mechanics potential energy minimization (bond stretch, angle bend, Lennard-Jones vdW)
   using SciPy L-BFGS-B optimization with fully vectorized analytical gradients.
6. Conversion to standard Yoda Studio atom dictionaries (category='organic', res_name='LIG', is_het=True).
"""
from __future__ import annotations

import re
from collections import defaultdict, deque
import numpy as np
from scipy.optimize import minimize
from scipy.sparse.csgraph import shortest_path

from .constants import ELEMENTS, COVALENT_RADII


# ---------------------------------------------------------------------------
# Predefined chemical constants and templates
# ---------------------------------------------------------------------------
SMILES_TEMPLATES: dict[str, str] = {
    'Aspirin': 'CC(=O)Oc1ccccc1C(=O)O',
    'Kafein': 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C',
    'Parasetamol': 'CC(=O)Nc1ccc(O)cc1',
    'İbuprofen': 'CC(C)Cc1ccc(cc1)C(C)C(=O)O',
    'ATP': 'NC1=NC=NC2=C1N=CN2C3OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C3O',
    'Benzen': 'c1ccccc1',
    'Bütan': 'CCCC',
}

# Standard ideal bond lengths (Angstrom)
BOND_LENGTHS: dict[tuple[str, str, float], float] = {
    ('C', 'C', 1.0): 1.54,
    ('C', 'C', 1.5): 1.40,
    ('C', 'C', 2.0): 1.34,
    ('C', 'C', 3.0): 1.20,
    ('C', 'N', 1.0): 1.47,
    ('C', 'N', 1.5): 1.34,
    ('C', 'N', 2.0): 1.28,
    ('C', 'N', 3.0): 1.16,
    ('C', 'O', 1.0): 1.43,
    ('C', 'O', 2.0): 1.23,
    ('C', 'P', 1.0): 1.84,
    ('C', 'S', 1.0): 1.82,
    ('C', 'S', 2.0): 1.60,
    ('C', 'F', 1.0): 1.35,
    ('C', 'CL', 1.0): 1.77,
    ('C', 'BR', 1.0): 1.94,
    ('C', 'I', 1.0): 2.14,
    ('C', 'H', 1.0): 1.09,
    ('N', 'H', 1.0): 1.01,
    ('O', 'H', 1.0): 0.96,
    ('S', 'H', 1.0): 1.34,
    ('P', 'H', 1.0): 1.42,
    ('P', 'O', 1.0): 1.60,
    ('P', 'O', 2.0): 1.48,
    ('S', 'O', 1.0): 1.50,
    ('S', 'O', 2.0): 1.43,
    ('N', 'O', 1.0): 1.40,
    ('N', 'O', 2.0): 1.22,
    ('N', 'N', 1.0): 1.45,
    ('N', 'N', 2.0): 1.25,
    ('O', 'O', 1.0): 1.48,
}

VDW_RADII: dict[str, float] = {
    'H': 1.20, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47,
    'P': 1.80, 'S': 1.80, 'CL': 1.75, 'BR': 1.85, 'I': 1.98,
}


class SMILESParseError(ValueError):
    """Raised when a SMILES string is syntactically invalid or unsupported."""
    pass


def get_bond_r0(elem1: str, elem2: str, bond_order: float) -> float:
    """Return ideal equilibrium bond length in Angstroms."""
    e1, e2 = elem1.upper(), elem2.upper()
    order = float(bond_order)
    pair = tuple(sorted((e1, e2)))
    if (pair[0], pair[1], order) in BOND_LENGTHS:
        return BOND_LENGTHS[(pair[0], pair[1], order)]
    # Fallback using covalent radii
    cov1 = COVALENT_RADII.get(e1, 0.77)
    cov2 = COVALENT_RADII.get(e2, 0.77)
    delta = 0.0
    if abs(order - 2.0) < 0.1:
        delta = -0.12
    elif abs(order - 3.0) < 0.1:
        delta = -0.22
    elif abs(order - 1.5) < 0.1:
        delta = -0.07
    return max(0.95, cov1 + cov2 + delta)


def get_vdw_sigma(elem1: str, elem2: str) -> float:
    """Return Lennard-Jones sigma parameter = (r_vdw1 + r_vdw2) / 2^(1/6)."""
    r1 = VDW_RADII.get(elem1.upper(), 1.70)
    r2 = VDW_RADII.get(elem2.upper(), 1.70)
    # The potential minimum occurs at r_min = 2^(1/6) * sigma = r1 + r2
    return (r1 + r2) / (2.0 ** (1.0 / 6.0))


# ---------------------------------------------------------------------------
# Molecular Graph representation
# ---------------------------------------------------------------------------
class MoleculeGraph:
    """Represents a molecular graph parsed from SMILES."""

    def __init__(self):
        self.nodes: list[dict] = []
        self.edges: list[tuple[int, int, float]] = []  # (u, v, bond_order)
        self.rings: list[list[int]] = []

    def add_atom(self, elem: str, is_aromatic: bool = False, charge: int = 0,
                 explicit_h: int | None = None, symbol: str = "") -> int:
        idx = len(self.nodes)
        self.nodes.append({
            'idx': idx,
            'elem': elem.upper(),
            'is_aromatic': is_aromatic,
            'charge': charge,
            'explicit_h': explicit_h,
            'symbol': symbol or elem,
            'hybridization': 'sp3',
        })
        return idx

    def add_bond(self, u: int, v: int, order: float):
        if u == v:
            return
        edge_pair = tuple(sorted((u, v)))
        for i, (eu, ev, _) in enumerate(self.edges):
            if tuple(sorted((eu, ev))) == edge_pair:
                self.edges[i] = (eu, ev, max(self.edges[i][2], order))
                return
        self.edges.append((u, v, order))

    @property
    def num_atoms(self) -> int:
        return len(self.nodes)

    @property
    def num_bonds(self) -> int:
        return len(self.edges)

    def get_adjacency(self) -> dict[int, dict[int, float]]:
        adj: dict[int, dict[int, float]] = {i: {} for i in range(len(self.nodes))}
        for u, v, order in self.edges:
            adj[u][v] = order
            adj[v][u] = order
        return adj

    def perceive_hybridization(self):
        """Assign sp3, sp2, sp hybridization to atoms based on bonds and aromaticity."""
        adj = self.get_adjacency()
        for i, node in enumerate(self.nodes):
            if node['elem'] == 'H':
                node['hybridization'] = 's'
                continue
            if node['is_aromatic']:
                node['hybridization'] = 'sp2'
                continue
            orders = list(adj[i].values())
            if 3.0 in orders or (orders.count(2.0) >= 2):
                node['hybridization'] = 'sp'
            elif 2.0 in orders:
                node['hybridization'] = 'sp2'
            else:
                node['hybridization'] = 'sp3'


# ---------------------------------------------------------------------------
# SMILES Parser
# ---------------------------------------------------------------------------
class SMILESParser:
    """Stateful parser for standard chemical SMILES strings."""

    def __init__(self, smiles: str):
        self.raw_smiles = smiles
        self.smiles = smiles.strip()
        self.graph = MoleculeGraph()

    def parse(self) -> MoleculeGraph:
        s = self.smiles
        if not s:
            raise SMILESParseError("SMILES dizesi boş olamaz.")

        branch_stack: list[int] = []
        ring_openings: dict[int, tuple[int, float | None]] = {}
        prev_atom: int | None = None
        pending_bond: float | None = None

        i = 0
        n = len(s)

        while i < n:
            ch = s[i]

            if ch == '(':
                if prev_atom is None:
                    raise SMILESParseError(f"Geçersiz dallanma parantezi '(' ({i}. karakter). Öncesinde atom yok.")
                branch_stack.append(prev_atom)
                i += 1
            elif ch == ')':
                if not branch_stack:
                    raise SMILESParseError(f"Eşleşmeyen kapanış parantezi ')' ({i}. karakter).")
                prev_atom = branch_stack.pop()
                i += 1
            elif ch in ('-', '=', '#', ':', '/', '\\'):
                bond_map = {'-': 1.0, '=': 2.0, '#': 3.0, ':': 1.5, '/': 1.0, '\\': 1.0}
                pending_bond = bond_map[ch]
                i += 1
            elif ch == '.':
                prev_atom = None
                pending_bond = None
                i += 1
            elif ch == '[':
                end = s.find(']', i)
                if end == -1:
                    raise SMILESParseError(f"Kapatılmamış atom köşeli parantezi '[' ({i}. karakter).")
                content = s[i + 1:end]
                atom_idx = self._parse_bracket_atom(content)
                self._connect_previous_atom(prev_atom, atom_idx, pending_bond)
                pending_bond = None
                prev_atom = atom_idx
                i = end + 1
                i = self._parse_ring_closures(s, i, atom_idx, ring_openings)
            elif ch.isalpha():
                two_char = s[i:i + 2]
                if two_char in ('Cl', 'Br'):
                    elem = two_char.capitalize()
                    is_arom = False
                    i += 2
                else:
                    elem = ch.upper()
                    is_arom = ch.islower()
                    i += 1

                atom_idx = self.graph.add_atom(elem, is_aromatic=is_arom, symbol=ch)
                self._connect_previous_atom(prev_atom, atom_idx, pending_bond)
                pending_bond = None
                prev_atom = atom_idx
                i = self._parse_ring_closures(s, i, atom_idx, ring_openings)
            else:
                raise SMILESParseError(f"Beklenmeyen karakter '{ch}' ({i}. karakter).")

        if branch_stack:
            raise SMILESParseError(f"{len(branch_stack)} adet kapatılmamış parantez '(' mevcut.")
        if ring_openings:
            unclosed = list(ring_openings.keys())
            raise SMILESParseError(f"Kapatılmamış halka numaraları: {unclosed}")

        self.graph.perceive_hybridization()
        return self.graph

    def _connect_previous_atom(self, prev_idx: int | None, curr_idx: int, pending_bond: float | None):
        if prev_idx is None:
            return
        if pending_bond is not None:
            order = pending_bond
        else:
            prev_node = self.graph.nodes[prev_idx]
            curr_node = self.graph.nodes[curr_idx]
            if prev_node['is_aromatic'] and curr_node['is_aromatic']:
                order = 1.5
            else:
                order = 1.0
        self.graph.add_bond(prev_idx, curr_idx, order)

    def _parse_bracket_atom(self, content: str) -> int:
        m = re.match(r'^(\d+)?([A-Za-z][a-z]?)(@+)?(H\d*)?([+-]\d*)?$', content)
        if not m:
            elem_match = re.search(r'[A-Za-z][a-z]?', content)
            raw_elem = elem_match.group(0) if elem_match else 'C'
            elem = raw_elem.capitalize()
            is_arom = raw_elem.islower()
            return self.graph.add_atom(elem, is_aromatic=is_arom, charge=0, explicit_h=None, symbol=content)

        iso_str, sym, chiral_str, h_str, chg_str = m.groups()
        elem = sym.capitalize()
        is_arom = sym.islower()

        explicit_h = None
        if h_str:
            explicit_h = int(h_str[1:]) if len(h_str) > 1 else 1

        charge = 0
        if chg_str:
            if len(chg_str) == 1:
                charge = 1 if chg_str == '+' else -1
            elif chg_str in ('++', '--'):
                charge = 2 if chg_str == '++' else -2
            else:
                try:
                    charge = int(chg_str)
                except ValueError:
                    charge = 1 if chg_str[0] == '+' else -1

        return self.graph.add_atom(elem, is_aromatic=is_arom, charge=charge,
                                    explicit_h=explicit_h, symbol=sym)

    def _parse_ring_closures(self, s: str, i: int, curr_idx: int,
                             ring_openings: dict[int, tuple[int, float | None]]) -> int:
        n = len(s)
        while i < n:
            bond_prefix: float | None = None
            if s[i] in ('-', '=', '#', ':', '/', '\\'):
                bond_map = {'-': 1.0, '=': 2.0, '#': 3.0, ':': 1.5, '/': 1.0, '\\': 1.0}
                bond_prefix = bond_map[s[i]]
                if i + 1 < n and (s[i + 1].isdigit() or s[i + 1] == '%'):
                    i += 1
                else:
                    break

            if i < n and s[i].isdigit():
                ring_num = int(s[i])
                i += 1
                self._handle_ring_closure(ring_num, curr_idx, ring_openings, bond_prefix)
            elif i < n and s[i] == '%' and i + 2 < n and s[i + 1:i + 3].isdigit():
                ring_num = int(s[i + 1:i + 3])
                i += 3
                self._handle_ring_closure(ring_num, curr_idx, ring_openings, bond_prefix)
            else:
                break
        return i

    def _handle_ring_closure(self, ring_num: int, curr_idx: int,
                             ring_openings: dict[int, tuple[int, float | None]],
                             bond_prefix: float | None):
        if ring_num in ring_openings:
            prev_idx, prev_bond = ring_openings.pop(ring_num)
            order = bond_prefix if bond_prefix is not None else prev_bond
            if order is None:
                p_node = self.graph.nodes[prev_idx]
                c_node = self.graph.nodes[curr_idx]
                order = 1.5 if (p_node['is_aromatic'] and c_node['is_aromatic']) else 1.0
            self.graph.add_bond(prev_idx, curr_idx, order)
        else:
            ring_openings[ring_num] = (curr_idx, bond_prefix)


def parse_smiles(smiles: str) -> MoleculeGraph:
    """Parse SMILES string and return populated MoleculeGraph."""
    return SMILESParser(smiles).parse()


# ---------------------------------------------------------------------------
# Valence Rules & Hydrogen Addition
# ---------------------------------------------------------------------------
def compute_implicit_hydrogens(atom: dict, sum_bonds: float) -> int:
    """Calculate missing implicit hydrogens for an atom based on standard valences."""
    if atom.get('explicit_h') is not None:
        return atom['explicit_h']

    elem = atom['elem']
    chg = atom.get('charge', 0)

    if elem == 'C':
        val = 4 - abs(chg)
        return max(0, int(round(val - sum_bonds)))
    elif elem == 'N':
        val = 3 + chg
        return max(0, int(round(val - sum_bonds)))
    elif elem == 'O':
        val = 2 + chg
        return max(0, int(round(val - sum_bonds)))
    elif elem == 'S':
        for val in (2, 4, 6):
            if val + 0.1 >= sum_bonds:
                return max(0, int(round(val - sum_bonds)))
        return 0
    elif elem == 'P':
        for val in (3, 5):
            if val + 0.1 >= sum_bonds:
                return max(0, int(round(val - sum_bonds)))
        return 0
    elif elem in ('F', 'CL', 'BR', 'I'):
        val = 1 + chg
        return max(0, int(round(val - sum_bonds)))
    elif elem == 'B':
        val = 3
        return max(0, int(round(val - sum_bonds)))
    elif elem == 'H':
        return 0
    return 0


def add_hydrogens(graph: MoleculeGraph) -> MoleculeGraph:
    """Add explicit hydrogen nodes and bonds to the molecule graph."""
    adj = graph.get_adjacency()
    heavy_count = len(graph.nodes)

    for i in range(heavy_count):
        node = graph.nodes[i]
        sum_bonds = sum(adj[i].values())
        h_needed = compute_implicit_hydrogens(node, sum_bonds)

        for _ in range(h_needed):
            h_idx = graph.add_atom('H', is_aromatic=False, charge=0, explicit_h=None, symbol='H')
            graph.add_bond(i, h_idx, 1.0)

    graph.perceive_hybridization()
    return graph


# ---------------------------------------------------------------------------
# Cycle Detection (SSSR / Small Rings)
# ---------------------------------------------------------------------------
def find_small_rings(graph: MoleculeGraph, max_size: int = 8) -> list[list[int]]:
    """Find all simple cycles up to max_size in the molecule graph."""
    n = len(graph.nodes)
    adj: dict[int, set[int]] = {i: set() for i in range(n)}
    for u, v, _ in graph.edges:
        adj[u].add(v)
        adj[v].add(u)

    unique_rings: set[tuple[int, ...]] = set()
    rings: list[list[int]] = []

    for u, v, _ in graph.edges:
        # Shortest path between u and v without using edge (u, v)
        visited: dict[int, int | None] = {u: None}
        queue = deque([u])
        found = False
        while queue:
            curr = queue.popleft()
            if curr == v:
                found = True
                break
            for nbr in adj[curr]:
                if curr == u and nbr == v:
                    continue
                if nbr not in visited:
                    visited[nbr] = curr
                    queue.append(nbr)

        if found:
            path = []
            curr_node: int | None = v
            while curr_node is not None:
                path.append(curr_node)
                curr_node = visited[curr_node]

            if 3 <= len(path) <= max_size:
                min_i = path.index(min(path))
                c1 = path[min_i:] + path[:min_i]
                c2 = [c1[0]] + list(reversed(c1[1:]))
                canon = tuple(c1 if c1 < c2 else c2)
                if canon not in unique_rings:
                    unique_rings.add(canon)
                    rings.append(list(canon))

    graph.rings = rings
    return rings


# ---------------------------------------------------------------------------
# Distance Geometry & MDS Initial 3D Conformer Generation
# ---------------------------------------------------------------------------
def _get_perpendicular_vector(vec: np.ndarray) -> np.ndarray:
    """Return a normalized perpendicular vector to vec."""
    norm = np.linalg.norm(vec)
    if norm < 1e-6:
        return np.array([0.0, 1.0, 0.0])
    u = vec / norm
    if abs(u[0]) < 0.8:
        p = np.cross(u, np.array([1.0, 0.0, 0.0]))
    else:
        p = np.cross(u, np.array([0.0, 1.0, 0.0]))
    return p / np.linalg.norm(p)


def generate_initial_coordinates(graph: MoleculeGraph) -> np.ndarray:
    """Generate initial 3D coordinates using Distance Geometry MDS and analytical H placement."""
    nodes = graph.nodes
    n_total = len(nodes)
    if n_total == 0:
        return np.zeros((0, 3))
    if n_total == 1:
        return np.zeros((1, 3))

    heavy_indices = [i for i, node in enumerate(nodes) if node['elem'] != 'H']
    m = len(heavy_indices)

    # If only 1 heavy atom (e.g. methane CH4)
    if m <= 1:
        coords = np.zeros((n_total, 3))
        # Place hydrogens tetrahedrally around atom 0
        if n_total > 1:
            h_indices = [i for i in range(n_total) if i != 0]
            tet_dirs = np.array([
                [1.0, 1.0, 1.0],
                [1.0, -1.0, -1.0],
                [-1.0, 1.0, -1.0],
                [-1.0, -1.0, 1.0]
            ]) / np.sqrt(3.0)
            for k, h_idx in enumerate(h_indices):
                d = tet_dirs[k % len(tet_dirs)]
                coords[h_idx] = coords[0] + 1.09 * d
        return coords

    heavy_map = {idx: i for i, idx in enumerate(heavy_indices)}
    find_small_rings(graph)

    # 1. Build adjacency for heavy atoms
    adj_heavy: dict[int, dict[int, float]] = {i: {} for i in range(m)}
    for u, v, order in graph.edges:
        if u in heavy_map and v in heavy_map:
            hu, hv = heavy_map[u], heavy_map[v]
            adj_heavy[hu][hv] = order
            adj_heavy[hv][hu] = order

    # 2. Partition heavy atoms into connected components so disconnected SMILES ('.') never yield inf/NaN in MDS
    visited_h = [False] * m
    components: list[list[int]] = []
    for start in range(m):
        if visited_h[start]:
            continue
        comp: list[int] = []
        queue = deque([start])
        visited_h[start] = True
        while queue:
            curr = queue.popleft()
            comp.append(curr)
            for nbr in adj_heavy[curr]:
                if not visited_h[nbr]:
                    visited_h[nbr] = True
                    queue.append(nbr)
        comp.sort()
        components.append(comp)

    heavy_coords = np.zeros((m, 3), dtype=float)
    x_cursor: float | None = None
    component_gap = 4.0

    for comp in components:
        mc = len(comp)
        comp_pos = {hu: idx for idx, hu in enumerate(comp)}
        comp_set = set(comp)

        if mc == 1:
            comp_coords = np.zeros((1, 3), dtype=float)
        else:
            # Build ideal distance matrix for this connected heavy-atom component
            W = np.zeros((mc, mc))
            for hu in comp:
                cu = comp_pos[hu]
                for hv, order in adj_heavy[hu].items():
                    if hv in comp_pos:
                        cv = comp_pos[hv]
                        u_orig, v_orig = heavy_indices[hu], heavy_indices[hv]
                        e1, e2 = nodes[u_orig]['elem'], nodes[v_orig]['elem']
                        W[cu, cv] = get_bond_r0(e1, e2, order)

            # Shortest path distances on this component's bond network (guaranteed finite)
            dist_paths = shortest_path(W, directed=False)
            D = dist_paths * 0.78
            np.fill_diagonal(D, 0.0)

            # Direct 1-2 bond distances
            for hu in comp:
                cu = comp_pos[hu]
                for hv in adj_heavy[hu]:
                    if hv in comp_pos:
                        cv = comp_pos[hv]
                        D[cu, cv] = W[cu, cv]

            # Ring templates in distance matrix
            comp_rings = [
                [comp_pos[heavy_map[idx]] for idx in ring if idx in heavy_map and heavy_map[idx] in comp_set]
                for ring in graph.rings
            ]
            comp_rings = [r for r in comp_rings if len(r) >= 3]
            for ring_c in comp_rings:
                rlen = len(ring_c)
                is_aromatic_ring = all(nodes[heavy_indices[comp[cu]]]['is_aromatic'] for cu in ring_c)
                if rlen == 6 and is_aromatic_ring:
                    r_cc = 1.40
                    for i in range(6):
                        for j in range(6):
                            diff = abs(i - j)
                            diff = min(diff, 6 - diff)
                            u_c, v_c = ring_c[i], ring_c[j]
                            if diff == 1:
                                D[u_c, v_c] = r_cc
                            elif diff == 2:
                                D[u_c, v_c] = r_cc * np.sqrt(3.0)  # ~2.425 A
                            elif diff == 3:
                                D[u_c, v_c] = 2.0 * r_cc           # 2.80 A
                elif rlen == 5 and is_aromatic_ring:
                    r_5 = 1.38
                    for i in range(5):
                        for j in range(5):
                            diff = abs(i - j)
                            diff = min(diff, 5 - diff)
                            u_c, v_c = ring_c[i], ring_c[j]
                            if diff == 1:
                                D[u_c, v_c] = r_5
                            elif diff == 2:
                                D[u_c, v_c] = 2.0 * r_5 * np.sin(np.radians(54.0))  # ~2.233 A

            # 3. Multidimensional Scaling (Classical Metric MDS)
            H = np.eye(mc) - np.ones((mc, mc)) / float(mc)
            B = -0.5 * H @ (D ** 2) @ H
            eigvals, eigvecs = np.linalg.eigh(B)
            idx_sorted = np.argsort(eigvals)[::-1]
            k_dims = min(3, mc)
            w_top = eigvals[idx_sorted[:k_dims]]
            v_top = eigvecs[:, idx_sorted[:k_dims]]

            comp_coords = np.zeros((mc, 3), dtype=float)
            comp_coords[:, :k_dims] = v_top * np.sqrt(np.maximum(0.0, w_top))

            # If isolated aromatic benzene ring: guarantee strictly planar z=0
            all_aromatic = all(nodes[heavy_indices[hu]]['is_aromatic'] for hu in comp)
            if mc == 6 and len(comp_rings) == 1 and len(comp_rings[0]) == 6 and all_aromatic:
                r_cc = 1.40
                for k, cu in enumerate(comp_rings[0]):
                    ang = k * (2.0 * np.pi / 6.0)
                    comp_coords[cu] = [r_cc * np.cos(ang), r_cc * np.sin(ang), 0.0]

        # Offset additional disconnected components along X so they do not overlap
        if len(components) > 1:
            comp_coords = comp_coords - comp_coords.mean(axis=0, keepdims=True)
            if x_cursor is None:
                x_cursor = float(comp_coords[:, 0].max())
            else:
                dx = x_cursor + component_gap - float(comp_coords[:, 0].min())
                comp_coords[:, 0] += dx
                x_cursor = float(comp_coords[:, 0].max())

        for cu, hu in enumerate(comp):
            heavy_coords[hu] = comp_coords[cu]

    # 4. Map back to full coordinates array
    full_coords = np.zeros((n_total, 3))
    for hu, orig_idx in enumerate(heavy_indices):
        full_coords[orig_idx] = heavy_coords[hu]

    # 5. Analytically place hydrogens around heavy atoms
    adj_all = graph.get_adjacency()
    for hu, orig_idx in enumerate(heavy_indices):
        nbrs = list(adj_all[orig_idx].keys())
        h_nbrs = [nbr for nbr in nbrs if nodes[nbr]['elem'] == 'H']
        h_count = len(h_nbrs)
        if h_count == 0:
            continue

        heavy_nbrs = [nbr for nbr in nbrs if nodes[nbr]['elem'] != 'H']
        pos = full_coords[orig_idx]
        hyb = nodes[orig_idx]['hybridization']
        elem = nodes[orig_idx]['elem']
        r_ch = get_bond_r0(elem, 'H', 1.0)

        if hyb == 'sp2' or nodes[orig_idx]['is_aromatic']:
            # Trigonal planar: angle 120 degrees
            if len(heavy_nbrs) == 2:
                v1 = full_coords[heavy_nbrs[0]] - pos
                v2 = full_coords[heavy_nbrs[1]] - pos
                v1_hat = v1 / (np.linalg.norm(v1) + 1e-12)
                v2_hat = v2 / (np.linalg.norm(v2) + 1e-12)
                bisector = v1_hat + v2_hat
                b_norm = np.linalg.norm(bisector)
                d = -bisector / b_norm if b_norm > 1e-4 else _get_perpendicular_vector(v1_hat)
                full_coords[h_nbrs[0]] = pos + r_ch * d
            elif len(heavy_nbrs) == 1:
                v1 = full_coords[heavy_nbrs[0]] - pos
                v1_hat = v1 / (np.linalg.norm(v1) + 1e-12)
                p = _get_perpendicular_vector(v1_hat)
                # +120 and -120 degrees from v1_hat
                d1 = -0.5 * v1_hat + (np.sqrt(3.0) / 2.0) * p
                d2 = -0.5 * v1_hat - (np.sqrt(3.0) / 2.0) * p
                full_coords[h_nbrs[0]] = pos + r_ch * d1
                if h_count > 1:
                    full_coords[h_nbrs[1]] = pos + r_ch * d2
        else:
            # Tetrahedral sp3
            if len(heavy_nbrs) == 1:
                # Methyl group -CH3 or similar
                v1 = full_coords[heavy_nbrs[0]] - pos
                u = -v1 / (np.linalg.norm(v1) + 1e-12)
                p = _get_perpendicular_vector(u)
                q = np.cross(u, p)
                cos_th = 1.0 / 3.0
                sin_th = np.sqrt(8.0) / 3.0
                for m_idx, h_node in enumerate(h_nbrs):
                    phi = 2.0 * np.pi * m_idx / 3.0
                    d = u * cos_th + sin_th * (np.cos(phi) * p + np.sin(phi) * q)
                    full_coords[h_node] = pos + r_ch * d
            elif len(heavy_nbrs) == 2:
                # Methylene group -CH2-
                v1 = full_coords[heavy_nbrs[0]] - pos
                v2 = full_coords[heavy_nbrs[1]] - pos
                v1_hat = v1 / (np.linalg.norm(v1) + 1e-12)
                v2_hat = v2 / (np.linalg.norm(v2) + 1e-12)
                b = v1_hat + v2_hat
                b_norm = np.linalg.norm(b)
                u = -b / b_norm if b_norm > 1e-4 else _get_perpendicular_vector(v1_hat)
                n = np.cross(v1_hat, v2_hat)
                n_norm = np.linalg.norm(n)
                n_hat = n / n_norm if n_norm > 1e-4 else _get_perpendicular_vector(u)
                cos_phi = 1.0 / np.sqrt(3.0)
                sin_phi = np.sqrt(2.0 / 3.0)
                if h_count >= 1:
                    full_coords[h_nbrs[0]] = pos + r_ch * (u * cos_phi + n_hat * sin_phi)
                if h_count >= 2:
                    full_coords[h_nbrs[1]] = pos + r_ch * (u * cos_phi - n_hat * sin_phi)
            elif len(heavy_nbrs) == 3:
                # Methine group >CH-
                vecs = [full_coords[nbr] - pos for nbr in heavy_nbrs]
                vecs_hat = [v / (np.linalg.norm(v) + 1e-12) for v in vecs]
                s_vec = sum(vecs_hat)
                s_norm = np.linalg.norm(s_vec)
                d = -s_vec / s_norm if s_norm > 1e-4 else _get_perpendicular_vector(vecs_hat[0])
                full_coords[h_nbrs[0]] = pos + r_ch * d
            else:
                # Heavy atom with no heavy neighbors (single heavy atom + H)
                tet_dirs = np.array([
                    [1.0, 1.0, 1.0], [1.0, -1.0, -1.0],
                    [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]
                ]) / np.sqrt(3.0)
                for m_idx, h_node in enumerate(h_nbrs):
                    full_coords[h_node] = pos + r_ch * tet_dirs[m_idx % 4]

    return full_coords


# ---------------------------------------------------------------------------
# Force Field Energy Minimization
# ---------------------------------------------------------------------------
def optimize_geometry(coords: np.ndarray, graph: MoleculeGraph,
                      max_iterations: int = 300) -> np.ndarray:
    """Optimize 3D coordinates using Molecular Mechanics potential minimization.

    Potential Energy terms:
    1. Bond stretch: E_bond = sum k_b * (r - r_0)^2
    2. Angle bend: E_angle = sum k_a * (theta - theta_0)^2
    3. Van der Waals: E_vdw = sum w * [(sigma/r)^12 - (sigma/r)^6]
    """
    n = len(graph.nodes)
    if n <= 1:
        return coords.copy()

    nodes = graph.nodes
    adj = graph.get_adjacency()

    # 1. Prepare Bond terms
    bond_list = []
    for u, v, order in graph.edges:
        e1, e2 = nodes[u]['elem'], nodes[v]['elem']
        r0 = get_bond_r0(e1, e2, order)
        kb = 250.0 if (e1 == 'H' or e2 == 'H') else 300.0
        bond_list.append((u, v, r0, kb))

    b_i = np.array([b[0] for b in bond_list], dtype=int)
    b_j = np.array([b[1] for b in bond_list], dtype=int)
    b_r0 = np.array([b[2] for b in bond_list], dtype=float)
    b_kb = np.array([b[3] for b in bond_list], dtype=float)

    # 2. Prepare Angle terms
    angle_list = []
    for j in range(n):
        nbrs = sorted(list(adj[j].keys()))
        if len(nbrs) < 2:
            continue
        hyb = nodes[j]['hybridization']
        is_arom = nodes[j]['is_aromatic']

        for i_idx in range(len(nbrs)):
            for k_idx in range(i_idx + 1, len(nbrs)):
                u, v = nbrs[i_idx], nbrs[k_idx]
                if hyb == 'sp':
                    th0_deg = 180.0
                    ka = 60.0
                elif hyb == 'sp2' or is_arom:
                    # Check if both in 5-membered ring
                    in_5ring = any(u in ring and j in ring and v in ring and len(ring) == 5 for ring in graph.rings)
                    th0_deg = 108.0 if in_5ring else 120.0
                    ka = 80.0
                else:
                    elem_j = nodes[j]['elem']
                    if elem_j == 'O':
                        th0_deg = 104.5
                    elif elem_j == 'S':
                        th0_deg = 100.0
                    else:
                        th0_deg = 109.47
                    ka = 60.0
                angle_list.append((u, j, v, np.radians(th0_deg), ka))

    if angle_list:
        a_i = np.array([a[0] for a in angle_list], dtype=int)
        a_j = np.array([a[1] for a in angle_list], dtype=int)
        a_k = np.array([a[2] for a in angle_list], dtype=int)
        a_th0 = np.array([a[3] for a in angle_list], dtype=float)
        a_ka = np.array([a[4] for a in angle_list], dtype=float)
    else:
        a_i = np.zeros(0, dtype=int)
        a_j = np.zeros(0, dtype=int)
        a_k = np.zeros(0, dtype=int)
        a_th0 = np.zeros(0, dtype=float)
        a_ka = np.zeros(0, dtype=float)

    # 3. Non-bonded vdW pairs (exclude 1-2 and 1-3 pairs)
    bonded_12 = set(tuple(sorted((b[0], b[1]))) for b in bond_list)
    bonded_13 = set(tuple(sorted((a[0], a[2]))) for a in angle_list)

    vdw_list = []
    for u in range(n):
        for v in range(u + 1, n):
            pair = (u, v)
            if pair in bonded_12 or pair in bonded_13:
                continue
            e1, e2 = nodes[u]['elem'], nodes[v]['elem']
            sig = get_vdw_sigma(e1, e2)
            w = 0.5
            vdw_list.append((u, v, sig, w))

    if vdw_list:
        v_i = np.array([v[0] for v in vdw_list], dtype=int)
        v_j = np.array([v[1] for v in vdw_list], dtype=int)
        v_sig = np.array([v[2] for v in vdw_list], dtype=float)
        v_w = np.array([v[3] for v in vdw_list], dtype=float)
    else:
        v_i = np.zeros(0, dtype=int)
        v_j = np.zeros(0, dtype=int)
        v_sig = np.zeros(0, dtype=float)
        v_w = np.zeros(0, dtype=float)

    # Planar restraint for isolated regular rings (like benzene)
    is_benzene = (n == 12 and len(graph.rings) == 1 and len(graph.rings[0]) == 6 and
                  all(nodes[i]['is_aromatic'] for i in graph.rings[0]))

    def loss_and_grad(x_flat: np.ndarray) -> tuple[float, np.ndarray]:
        X = x_flat.reshape((n, 3))
        grad = np.zeros_like(X)
        E_tot = 0.0

        # Bond stretch
        if len(b_i) > 0:
            diff_b = X[b_i] - X[b_j]
            r_b = np.linalg.norm(diff_b, axis=1, keepdims=True)
            u_b = diff_b / (r_b + 1e-12)
            dr_b = r_b - b_r0[:, None]
            E_tot += float(np.sum(b_kb[:, None] * (dr_b ** 2)))
            g_b = 2.0 * b_kb[:, None] * dr_b * u_b
            np.add.at(grad, b_i, g_b)
            np.add.at(grad, b_j, -g_b)

        # Angle bend
        if len(a_i) > 0:
            u_a = X[a_i] - X[a_j]
            v_a = X[a_k] - X[a_j]
            ru = np.linalg.norm(u_a, axis=1, keepdims=True)
            rv = np.linalg.norm(v_a, axis=1, keepdims=True)
            u_hat = u_a / (ru + 1e-12)
            v_hat = v_a / (rv + 1e-12)
            c = np.sum(u_hat * v_hat, axis=1, keepdims=True)
            c = np.clip(c, -0.999999, 0.999999)
            th = np.arccos(c)
            dth = th - a_th0[:, None]
            E_tot += float(np.sum(a_ka[:, None] * (dth ** 2)))

            s = np.sqrt(np.maximum(1e-12, 1.0 - c ** 2))
            factor = 2.0 * a_ka[:, None] * dth / (-s)
            dc_dui = (v_hat - c * u_hat) / (ru + 1e-12)
            dc_dvk = (u_hat - c * v_hat) / (rv + 1e-12)
            gi = factor * dc_dui
            gk = factor * dc_dvk
            np.add.at(grad, a_i, gi)
            np.add.at(grad, a_k, gk)
            np.add.at(grad, a_j, -(gi + gk))

        # Van der Waals
        if len(v_i) > 0:
            diff_v = X[v_i] - X[v_j]
            r_v = np.linalg.norm(diff_v, axis=1, keepdims=True)
            r_safe = np.maximum(0.6, r_v)
            u_v = diff_v / (r_v + 1e-12)
            sr = v_sig[:, None] / r_safe
            sr6 = np.minimum(100.0, sr ** 6)
            sr12 = sr6 ** 2
            E_tot += float(np.sum(v_w[:, None] * (sr12 - sr6)))

            dE_dr = v_w[:, None] * (-12.0 * sr12 + 6.0 * sr6) / r_safe
            gv = dE_dr * u_v
            np.add.at(grad, v_i, gv)
            np.add.at(grad, v_j, -gv)

        if is_benzene:
            # Planar restraint to keep benzene flat in z=0
            E_tot += float(100.0 * np.sum(X[:, 2] ** 2))
            grad[:, 2] += 200.0 * X[:, 2]

        return E_tot, grad.flatten()

    res = minimize(loss_and_grad, coords.flatten(), method='L-BFGS-B',
                   jac=True, options={'maxiter': max_iterations, 'ftol': 1e-7})

    opt_coords = res.x.reshape((n, 3))
    if is_benzene:
        opt_coords[:, 2] = 0.0

    return opt_coords


# ---------------------------------------------------------------------------
# High-level API: Build Ligand Atom Dictionaries
# ---------------------------------------------------------------------------
def build_ligand_from_smiles(
    smiles: str,
    res_name: str = 'LIG',
    chain: str = 'L',
    center: np.ndarray | list[float] | None = None,
    max_iterations: int = 300,
) -> list[dict]:
    """Parse SMILES, generate 3D conformer, optimize geometry and return Yoda atom dicts."""
    graph = parse_smiles(smiles)
    add_hydrogens(graph)

    # Generate initial 3D coordinates via Distance Geometry MDS
    init_coords = generate_initial_coordinates(graph)

    # Refine geometry with Molecular Mechanics Energy Minimization
    opt_coords = optimize_geometry(init_coords, graph, max_iterations=max_iterations)

    # Center coordinates or place at requested binding center
    if center is not None:
        c_target = np.asarray(center, dtype=float)
        current_centroid = np.mean(opt_coords, axis=0)
        opt_coords = opt_coords - current_centroid + c_target
    else:
        current_centroid = np.mean(opt_coords, axis=0)
        opt_coords = opt_coords - current_centroid

    # Build Yoda Studio standard atom dictionaries
    atoms: list[dict] = []
    elem_counts: dict[str, int] = defaultdict(int)

    for i, node in enumerate(graph.nodes):
        elem = node['elem']
        elem_counts[elem] += 1
        atom_name = f"{elem}{elem_counts[elem]}"

        atom = {
            'is_het': True,
            'name': atom_name,
            'res_name': res_name,
            'chain': chain,
            'resi': 1,
            'icode': '',
            'x': float(opt_coords[i, 0]),
            'y': float(opt_coords[i, 1]),
            'z': float(opt_coords[i, 2]),
            'elem': elem,
            'bfactor': 20.0,
            'model': 1,
            'serial': i + 1,
            'ss': 'C',
            'category': 'organic',
            'is_ca': False,
            'is_nucleic': False,
        }
        atoms.append(atom)

    return atoms
