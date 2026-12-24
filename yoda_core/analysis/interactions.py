"""Non-covalent interactions, binding-site detection, Ramachandran, and structural analysis.

Pure NumPy / SciPy (Qt-free, VTK-free).
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from ..constants import AA3TO1, NUC3TO1, NUCLEIC_RESIDUES
from ..geometry.primitives import _dihedral_deg
from ..io.pdb import PDBParser
from ..sasa import compute_sasa


def chain_sequences(atoms) -> dict[str, str]:
    """Return 1-letter primary sequences per polymer chain (first model)."""
    if not atoms:
        return {}
    first_model = atoms[0].get('model', 1)
    by_chain: dict[str, dict[tuple[int, str], str]] = {}
    for a in atoms:
        if a.get('model', 1) != first_model or a.get('category') != 'polymer':
            continue
        ch = a.get('chain') or 'A'
        key = (int(a.get('resi', 0)), a.get('icode', ''))
        res_map = by_chain.setdefault(ch, {})
        if key not in res_map:
            rname = a.get('res_name', 'UNK').upper()
            if rname in AA3TO1:
                res_map[key] = AA3TO1[rname]
            elif rname in NUCLEIC_RESIDUES:
                res_map[key] = NUC3TO1.get(rname, rname[-1])
            else:
                res_map[key] = 'X'
    return {
        ch: "".join(res_map[k] for k in sorted(res_map))
        for ch in sorted(by_chain)
    }


_HYDROPHOBIC_RES = {'ALA', 'VAL', 'ILE', 'LEU', 'MET', 'PHE', 'TRP', 'PRO', 'CYS', 'CYX', 'CYM', 'MSE'}
_CHARGED_POS_RES = {'ARG', 'LYS', 'HIS', 'HID', 'HIE', 'HIP', 'LYN'}
_CHARGED_NEG_RES = {'ASP', 'GLU', 'ASH', 'GLH'}
_POLAR_RES = {'SER', 'THR', 'ASN', 'GLN', 'TYR', 'GLY', 'SEC', 'PYL'}


def classify_residue_physicochemical(res_name: str, is_nucleic: bool = False) -> str:
    """Classify a residue into physicochemical category:
    ``'hydrophobic'`` | ``'charged_pos'`` | ``'charged_neg'`` | ``'polar'`` | ``'nucleic'`` | ``'other'``.
    """
    r = (res_name or 'UNK').upper()
    if is_nucleic or r in NUCLEIC_RESIDUES:
        return 'nucleic'
    if r in _HYDROPHOBIC_RES:
        return 'hydrophobic'
    if r in _CHARGED_POS_RES:
        return 'charged_pos'
    if r in _CHARGED_NEG_RES:
        return 'charged_neg'
    if r in _POLAR_RES:
        return 'polar'
    return 'other'


def extract_chain_residues(atoms) -> dict[str, list[dict]]:
    """Extract ordered primary sequence residue metadata per chain for the active model.

    Each residue dict contains:
    ``chain``, ``resi``, ``icode``, ``res_name``, ``one_letter``, ``ss``,
    ``phys_class``, ``atom_indices``, ``ca_index``, ``ca_coord``.
    """
    if not atoms:
        return {}
    first_model = atoms[0].get('model', 1)
    has_polymer = any(a.get('model', 1) == first_model and a.get('category') == 'polymer' for a in atoms)

    by_chain: dict[str, dict[tuple[int, str], dict]] = {}
    for idx, a in enumerate(atoms):
        if a.get('model', 1) != first_model:
            continue
        cat = a.get('category', 'polymer')
        if has_polymer:
            if cat != 'polymer':
                continue
        else:
            if cat == 'solvent':
                continue

        ch = a.get('chain') or 'A'
        resi = int(a.get('resi', 0))
        icode = a.get('icode', '') or ''
        key = (resi, icode)
        chain_map = by_chain.setdefault(ch, {})
        rec = chain_map.get(key)
        if rec is None:
            rname = (a.get('res_name') or 'UNK').upper()
            if rname in AA3TO1:
                one_let = AA3TO1[rname]
            elif rname in NUCLEIC_RESIDUES:
                one_let = NUC3TO1.get(rname, rname[-1])
            else:
                one_let = 'X'
            is_nuc = bool(a.get('is_nucleic')) or (rname in NUCLEIC_RESIDUES)
            rec = {
                'chain': ch,
                'resi': resi,
                'icode': icode,
                'res_name': rname,
                'one_letter': one_let,
                'ss': a.get('ss', 'C') or 'C',
                'phys_class': classify_residue_physicochemical(rname, is_nuc),
                'atom_indices': [],
                'ca_index': idx,
                'ca_coord': (float(a['x']), float(a['y']), float(a['z'])),
                '_has_ca': False,
                '_has_c4': False,
            }
            chain_map[key] = rec

        rec['atom_indices'].append(idx)
        aname = (a.get('name') or '').strip().upper()
        if a.get('ss') in ('H', 'E') and rec['ss'] == 'C':
            rec['ss'] = a['ss']
        if (aname == 'CA' or a.get('is_ca')) and not rec['_has_ca']:
            rec['ca_index'] = idx
            rec['ca_coord'] = (float(a['x']), float(a['y']), float(a['z']))
            rec['ss'] = a.get('ss', rec['ss']) or rec['ss']
            rec['_has_ca'] = True
        elif aname in ("C4'", "C4*", "P") and not rec['_has_ca'] and not rec['_has_c4']:
            rec['ca_index'] = idx
            rec['ca_coord'] = (float(a['x']), float(a['y']), float(a['z']))
            rec['_has_c4'] = True

    result: dict[str, list[dict]] = {}
    for ch in sorted(by_chain):
        chain_map = by_chain[ch]
        res_list = []
        for k in sorted(chain_map):
            item = chain_map[k]
            item.pop('_has_ca', None)
            item.pop('_has_c4', None)
            res_list.append(item)
        result[ch] = res_list
    return result


def compute_ramachandran(atoms) -> list[dict]:
    """Compute backbone (phi, psi) torsion angles in degrees for protein residues.

    Returns a list of dicts with keys:
    ``chain``, ``resi``, ``icode``, ``res_name``, ``phi``, ``psi``, ``region``
    (``'favored'`` | ``'allowed'`` | ``'outlier'``).
    """
    if not atoms:
        return []
    first_model = atoms[0].get('model', 1)
    residues_by_chain: dict[str, dict[tuple[int, str], dict]] = {}
    for a in atoms:
        if a.get('model', 1) != first_model or a.get('category') != 'polymer' or a.get('is_nucleic'):
            continue
        nm = a.get('name')
        if nm not in ('N', 'CA', 'C'):
            continue
        ch = a.get('chain') or 'A'
        key = (int(a.get('resi', 0)), a.get('icode', ''))
        rec = residues_by_chain.setdefault(ch, {}).setdefault(
            key, {'res_name': a.get('res_name', 'UNK'), 'atoms': {}}
        )
        rec['atoms'][nm] = np.array([a['x'], a['y'], a['z']], dtype=float)

    results = []
    for ch in sorted(residues_by_chain):
        ordered_keys = sorted(residues_by_chain[ch])
        n_res = len(ordered_keys)
        for idx, key in enumerate(ordered_keys):
            cur = residues_by_chain[ch][key]
            at = cur['atoms']
            if not ('N' in at and 'CA' in at and 'C' in at):
                continue
            phi = None
            psi = None
            if idx > 0:
                prev_at = residues_by_chain[ch][ordered_keys[idx - 1]]['atoms']
                if 'C' in prev_at and np.linalg.norm(at['N'] - prev_at['C']) < 2.0:
                    phi = _dihedral_deg(prev_at['C'], at['N'], at['CA'], at['C'])
            if idx + 1 < n_res:
                next_at = residues_by_chain[ch][ordered_keys[idx + 1]]['atoms']
                if 'N' in next_at and np.linalg.norm(next_at['N'] - at['C']) < 2.0:
                    psi = _dihedral_deg(at['N'], at['CA'], at['C'], next_at['N'])
            if phi is None or psi is None:
                continue

            rname = cur['res_name']
            in_alpha = (-140.0 <= phi <= -30.0) and (-90.0 <= psi <= 30.0)
            in_beta = (-180.0 <= phi <= -40.0) and (psi >= 80.0 or psi <= -140.0)
            in_lalpha = (30.0 <= phi <= 100.0) and (-20.0 <= psi <= 90.0)
            if in_alpha or in_beta or in_lalpha or rname == 'GLY':
                region = 'favored'
            elif (-180.0 <= phi <= -15.0 and -180.0 <= psi <= 180.0) or (15.0 <= phi <= 130.0 and -60.0 <= psi <= 120.0):
                region = 'allowed'
            else:
                region = 'outlier'
            results.append({
                'chain': ch, 'resi': key[0], 'icode': key[1], 'res_name': rname,
                'phi': round(phi, 2), 'psi': round(psi, 2), 'region': region,
            })
    return results


def find_binding_site_residues(atoms, cutoff: float = 4.5) -> list[dict]:
    """Identify polymer binding-pocket residues within ``cutoff`` Angstroms of each
    organic ligand or inorganic cofactor/ion in the first model."""
    if not atoms:
        return []
    first_model = atoms[0].get('model', 1)
    model_atoms = [a for a in atoms if a.get('model', 1) == first_model]
    poly_atoms = [a for a in model_atoms if a.get('category') == 'polymer']
    if not poly_atoms:
        return []

    poly_coords = np.array([[a['x'], a['y'], a['z']] for a in poly_atoms], dtype=float)

    lig_groups: dict[tuple, list[dict]] = {}
    for a in model_atoms:
        if a.get('category') in ('organic', 'inorganic'):
            key = (a.get('chain') or 'A', int(a.get('resi', 0)), a.get('icode', ''),
                   a.get('res_name', 'LIG'), a.get('category'))
            lig_groups.setdefault(key, []).append(a)

    sites = []
    for (ch, resi, icode, rname, cat), members in sorted(lig_groups.items()):
        lig_coords = np.array([[m['x'], m['y'], m['z']] for m in members], dtype=float)
        lig_tree = cKDTree(lig_coords)
        dists, _ = lig_tree.query(poly_coords, k=1)
        hit_indices = np.nonzero(dists <= cutoff)[0]
        pocket_map: dict[tuple, float] = {}
        for idx in hit_indices:
            pa = poly_atoms[int(idx)]
            pkey = (pa.get('chain') or 'A', int(pa.get('resi', 0)), pa.get('icode', ''), pa.get('res_name', 'UNK'))
            d_val = float(dists[int(idx)])
            if pkey not in pocket_map or d_val < pocket_map[pkey]:
                pocket_map[pkey] = d_val
        pocket_list = [
            {'chain': k[0], 'resi': k[1], 'icode': k[2], 'res_name': k[3], 'min_dist': round(pocket_map[k], 2)}
            for k in sorted(pocket_map, key=lambda x: (pocket_map[x], x[0], x[1]))
        ]
        sites.append({
            'ligand_chain': ch, 'ligand_resi': resi, 'ligand_icode': icode,
            'ligand_name': rname, 'ligand_category': cat, 'n_atoms': len(members),
            'pocket_residues': pocket_list,
        })
    return sites


# ---------------------------------------------------------------------------
# Non-Covalent Interactions (H-Bonds, Salt Bridges, Disulfide Bridges)
# ---------------------------------------------------------------------------
def detect_disulfide_bridges(atoms, min_dist: float = 1.8, max_dist: float = 2.6) -> list[dict]:
    """Detect disulfide bridges between cysteine residues (SG - SG)."""
    if not atoms:
        return []
    first_model = atoms[0].get('model', 1)
    sg_atoms = [
        a for a in atoms
        if a.get('model', 1) == first_model
        and a.get('res_name', '').upper() in ('CYS', 'CYX')
        and a.get('elem') == 'S'
        and a.get('name') == 'SG'
    ]
    if len(sg_atoms) < 2:
        return []
    coords = np.array([[a['x'], a['y'], a['z']] for a in sg_atoms], dtype=float)
    tree = cKDTree(coords)
    pairs = tree.query_pairs(r=max_dist, output_type='ndarray')
    bridges = []
    for i, j in pairs:
        a1, a2 = sg_atoms[int(i)], sg_atoms[int(j)]
        rkey1 = (a1.get('chain') or 'A', int(a1.get('resi', 0)), a1.get('icode', ''))
        rkey2 = (a2.get('chain') or 'A', int(a2.get('resi', 0)), a2.get('icode', ''))
        if rkey1 == rkey2:
            continue
        d = float(np.linalg.norm(coords[i] - coords[j]))
        if d < min_dist:
            continue
        bridges.append({
            'type': 'disulfide',
            'distance': round(d, 2),
            'atom1': a1, 'atom2': a2,
            'res1': rkey1[1], 'res2': rkey2[1],
            'chain1': rkey1[0], 'resi1': rkey1[1], 'icode1': rkey1[2], 'resn1': a1.get('res_name', 'CYS'), 'name1': a1.get('name', 'SG'),
            'chain2': rkey2[0], 'resi2': rkey2[1], 'icode2': rkey2[2], 'resn2': a2.get('res_name', 'CYS'), 'name2': a2.get('name', 'SG'),
        })
    bridges.sort(key=lambda x: (x['chain1'], x['resi1'], x['chain2'], x['resi2']))
    return bridges


def detect_salt_bridges(atoms, cutoff: float = 4.0) -> list[dict]:
    """Detect salt bridges between acidic (ASP/GLU) and basic (LYS/ARG/HIS) sidechains."""
    if not atoms:
        return []
    first_model = atoms[0].get('model', 1)
    acidic_names = {
        'ASP': {'OD1', 'OD2'},
        'GLU': {'OE1', 'OE2'},
    }
    basic_names = {
        'LYS': {'NZ'},
        'ARG': {'NH1', 'NH2', 'NE'},
        'HIS': {'ND1', 'NE2'},
    }
    acid_atoms = []
    base_atoms = []
    for a in atoms:
        if a.get('model', 1) != first_model:
            continue
        rname = a.get('res_name', '').upper()
        aname = a.get('name', '').upper()
        if rname in acidic_names and aname in acidic_names[rname]:
            acid_atoms.append(a)
        elif rname in basic_names and aname in basic_names[rname]:
            base_atoms.append(a)

    if not acid_atoms or not base_atoms:
        return []

    acid_coords = np.array([[a['x'], a['y'], a['z']] for a in acid_atoms], dtype=float)
    base_coords = np.array([[b['x'], b['y'], b['z']] for b in base_atoms], dtype=float)
    base_tree = cKDTree(base_coords)

    salt_bridges = []
    seen_pairs = set()
    for i, a1 in enumerate(acid_atoms):
        hits = base_tree.query_ball_point(acid_coords[i], r=cutoff)
        for j in hits:
            a2 = base_atoms[j]
            rkey1 = (a1.get('chain') or 'A', int(a1.get('resi', 0)), a1.get('icode', ''))
            rkey2 = (a2.get('chain') or 'A', int(a2.get('resi', 0)), a2.get('icode', ''))
            if rkey1 == rkey2:
                continue
            pair_key = (rkey1, a1['name'], rkey2, a2['name'])
            if pair_key in seen_pairs:
                continue
            seen_pairs.add(pair_key)
            d = float(np.linalg.norm(acid_coords[i] - base_coords[j]))
            salt_bridges.append({
                'type': 'salt_bridge',
                'distance': round(d, 2),
                'atom1': a1, 'atom2': a2,
                'res1': rkey1[1], 'res2': rkey2[1],
                'cation_res': rkey2[1], 'anion_res': rkey1[1],
                'chain_cat': rkey2[0], 'chain_an': rkey1[0],
                'chain1': rkey1[0], 'resi1': rkey1[1], 'icode1': rkey1[2], 'resn1': a1.get('res_name'), 'name1': a1.get('name'),
                'chain2': rkey2[0], 'resi2': rkey2[1], 'icode2': rkey2[2], 'resn2': a2.get('res_name'), 'name2': a2.get('name'),
            })
    salt_bridges.sort(key=lambda x: (x['distance'], x['chain1'], x['resi1']))
    return salt_bridges


def detect_hydrogen_bonds(atoms, min_dist: float = 2.2, max_dist: float = 3.5) -> list[dict]:
    """Detect hydrogen bonds (donor N/O -- acceptor O/N, 2.2 <= d <= 3.5 A).

    Excludes intra-residue pairs, adjacent peptide backbone atoms (|resi1 - resi2| <= 1),
    and existing covalent bonds.
    """
    if not atoms:
        return []
    first_model = atoms[0].get('model', 1)
    target_atoms = [
        a for a in atoms
        if a.get('model', 1) == first_model and a.get('elem') in ('N', 'O')
    ]
    if len(target_atoms) < 2:
        return []

    coords = np.array([[a['x'], a['y'], a['z']] for a in target_atoms], dtype=float)
    tree = cKDTree(coords)
    pairs = tree.query_pairs(r=max_dist, output_type='ndarray')
    if len(pairs) == 0:
        return []

    bonds_list = []
    for i, j in pairs:
        a1, a2 = target_atoms[int(i)], target_atoms[int(j)]
        rkey1 = (a1.get('chain') or 'A', int(a1.get('resi', 0)), a1.get('icode', ''))
        rkey2 = (a2.get('chain') or 'A', int(a2.get('resi', 0)), a2.get('icode', ''))
        if rkey1 == rkey2:
            continue
        if rkey1[0] == rkey2[0] and a1.get('category') == 'polymer' and a2.get('category') == 'polymer':
            if a1.get('name') in ('N', 'O') and a2.get('name') in ('N', 'O'):
                if abs(rkey1[1] - rkey2[1]) <= 1:
                    continue
        d = float(np.linalg.norm(coords[i] - coords[j]))
        if d < min_dist:
            continue
        bonds_list.append({
            'type': 'hbond',
            'distance': round(d, 2),
            'atom1': a1, 'atom2': a2,
            'res1': rkey1[1], 'res2': rkey2[1],
            'donor_res': rkey1[1], 'acceptor_res': rkey2[1],
            'chain_d': rkey1[0], 'chain_a': rkey2[0],
            'chain1': rkey1[0], 'resi1': rkey1[1], 'icode1': rkey1[2], 'resn1': a1.get('res_name'), 'name1': a1.get('name'),
            'chain2': rkey2[0], 'resi2': rkey2[1], 'icode2': rkey2[2], 'resn2': a2.get('res_name'), 'name2': a2.get('name'),
        })
    bonds_list.sort(key=lambda x: (x['distance'], x['chain1'], x['resi1']))
    return bonds_list


def detect_non_covalent_interactions(atoms) -> dict:
    """Aggregate all non-covalent interactions (hydrogen bonds, salt bridges, disulfide bridges)."""
    hbonds = detect_hydrogen_bonds(atoms)
    salt_bridges = detect_salt_bridges(atoms)
    disulfides = detect_disulfide_bridges(atoms)
    return {
        'hbonds': hbonds,
        'hydrogen_bonds': hbonds,
        'salt_bridges': salt_bridges,
        'disulfides': disulfides,
        'disulfide_bridges': disulfides,
        'total': len(hbonds) + len(salt_bridges) + len(disulfides),
    }


def analyze_structure(atoms, bonds=None, *, interactions=None, sasa=None) -> dict:
    """Compute a complete biophysical and structural summary for ``atoms``."""
    if not atoms:
        return {
            'n_atoms': 0, 'n_bonds': 0, 'n_models': 0, 'chains': [],
            'counts_by_category': {'polymer': 0, 'organic': 0, 'inorganic': 0, 'solvent': 0},
            'radius_of_gyration': 0.0, 'centroid': (0.0, 0.0, 0.0), 'bbox_dims': (0.0, 0.0, 0.0),
            'ss_counts': {'H': 0, 'E': 0, 'C': 0}, 'ss_fractions': {'H': 0.0, 'E': 0.0, 'C': 0.0},
            'mean_bfactor': 0.0, 'min_bfactor': 0.0, 'max_bfactor': 0.0,
            'ramachandran': [], 'ramachandran_summary': {'n_evaluated': 0, 'n_favored': 0, 'n_allowed': 0, 'n_outlier': 0, 'favored_pct': 0.0},
            'binding_sites': [], 'sequences': {},
            'interactions': {'hbonds': [], 'salt_bridges': [], 'disulfides': [], 'total': 0},
            'sasa': compute_sasa([]),
        }
    if bonds is None:
        bonds = PDBParser.find_bonds(atoms)
    models = sorted({a.get('model', 1) for a in atoms})
    chains = sorted({a.get('chain') or 'A' for a in atoms})
    cats = {'polymer': 0, 'organic': 0, 'inorganic': 0, 'solvent': 0}
    for a in atoms:
        c = a.get('category', 'polymer')
        cats[c] = cats.get(c, 0) + 1

    coords = np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)
    centroid = coords.mean(axis=0)
    rg = float(np.sqrt(np.mean(np.sum((coords - centroid) ** 2, axis=1))))
    bbox = coords.max(axis=0) - coords.min(axis=0)

    first_model = models[0]
    res_ss = {}
    for a in atoms:
        if a.get('model', 1) == first_model and a.get('category') == 'polymer':
            rkey = (a.get('chain') or 'A', int(a.get('resi', 0)), a.get('icode', ''))
            res_ss.setdefault(rkey, a.get('ss', 'C'))
    ss_counts = {'H': 0, 'E': 0, 'C': 0}
    for s in res_ss.values():
        ss_counts[s if s in ss_counts else 'C'] += 1
    total_res = max(1, sum(ss_counts.values()))
    ss_fractions = {k: round(100.0 * v / total_res, 1) for k, v in ss_counts.items()}

    bfactors = np.array([float(a.get('bfactor', 0.0)) for a in atoms], dtype=float)
    rama = compute_ramachandran(atoms)
    n_eval = len(rama)
    n_fav = sum(1 for r in rama if r['region'] == 'favored')
    n_all = sum(1 for r in rama if r['region'] == 'allowed')
    n_out = sum(1 for r in rama if r['region'] == 'outlier')
    fav_pct = round(100.0 * n_fav / n_eval, 1) if n_eval else 0.0

    return {
        'n_atoms': len(atoms),
        'n_bonds': len(bonds),
        'n_models': len(models),
        'chains': chains,
        'counts_by_category': cats,
        'radius_of_gyration': round(rg, 2),
        'centroid': tuple(round(float(x), 2) for x in centroid),
        'bbox_dims': tuple(round(float(x), 2) for x in bbox),
        'ss_counts': ss_counts,
        'ss_fractions': ss_fractions,
        'mean_bfactor': round(float(bfactors.mean()), 2),
        'min_bfactor': round(float(bfactors.min()), 2),
        'max_bfactor': round(float(bfactors.max()), 2),
        'ramachandran': rama,
        'ramachandran_summary': {
            'n_evaluated': n_eval, 'n_favored': n_fav,
            'n_allowed': n_all, 'n_outlier': n_out, 'favored_pct': fav_pct,
        },
        'binding_sites': find_binding_site_residues(atoms, cutoff=4.5),
        'sequences': chain_sequences(atoms),
        'interactions': interactions if interactions is not None else detect_non_covalent_interactions(atoms),
        'sasa': sasa if sasa is not None else compute_sasa(atoms),
    }
