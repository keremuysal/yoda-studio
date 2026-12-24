"""PDB structure parsing, secondary structure assignment, bond perception, and PDB writer.

Qt-free and VTK-free.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from ..constants import (
    AA3TO1, COVALENT_RADII, ELEMENTS, INORGANIC_RESIDUES, NON_BONDING_ELEMENTS,
    NUCLEIC_RESIDUES, WATER_RESIDUES,
)


@dataclass
class ParseReport:
    """Summary of what the parser did, so the UI can tell the user."""
    fmt: str = 'pdb'
    n_atoms: int = 0
    n_models: int = 1
    model_used: int | None = None
    skipped_short: int = 0
    skipped_bad_coord: int = 0
    skipped_altloc: int = 0
    skipped_other_models: int = 0
    bad_resi: int = 0
    ss_source: str = 'none'          # 'file' | 'heuristic' | 'none'
    warnings: list[str] = field(default_factory=list)
    title: str = ""
    classification: str = ""
    dep_date: str = ""
    exp_method: str = ""
    resolution: float | None = None
    structure_id: str = ""

    @property
    def skipped_total(self):
        return self.skipped_short + self.skipped_bad_coord + self.skipped_altloc

    def summary(self):
        parts = [f"{self.n_atoms} atoms"]
        if self.n_models > 1:
            parts.append(f"model {self.model_used} of {self.n_models}")
        if self.skipped_total:
            parts.append(f"{self.skipped_total} lines skipped")
        return ", ".join(parts)


# ---------------------------------------------------------------------------
# Element inference
# ---------------------------------------------------------------------------
def infer_element(raw_name: str, res_name: str, is_het: bool, column_elem: str = "") -> str:
    """Return a key of ELEMENTS for an atom.

    * Uses the PDB element column (77-78) when it holds a known element.
    * Otherwise applies the PDB naming convention: a two-letter element only when the
      atom name occupies columns 13-14 *and* the atom is an ion/HETATM whose residue
      name equals the element (``ZN``, ``CA`` calcium).  Protein ``" CA "`` (alpha
      carbon) therefore resolves to carbon.
    """
    col = (column_elem or "").strip().upper()
    if col == 'D':
        col = 'H'
    if col in ELEMENTS and col != 'DEFAULT':
        return col
    if col and col[0] in ELEMENTS and col[0] != 'DEFAULT' and len(col) > 1 and not col[1].isalpha():
        return col[0]

    stripped = raw_name.strip().upper()
    letters = re.sub(r'[^A-Z]', '', stripped)
    if not letters:
        return 'DEFAULT'
    if is_het and len(letters) >= 2:
        cand = letters[:2]
        if cand in ('CL', 'BR', 'FE', 'ZN', 'MG', 'MN', 'CU', 'NI', 'CO', 'SE'):
            return cand
        if res_name.upper() == cand or stripped == cand:
            return cand if (cand in ELEMENTS and cand != 'DEFAULT') else 'DEFAULT'
    if len(raw_name) >= 2 and raw_name[0].isalpha() and len(letters) >= 2:
        cand = raw_name[:2].strip().upper()
        if is_het and (res_name.upper() == cand or letters == cand):
            return cand if (cand in ELEMENTS and cand != 'DEFAULT') else 'DEFAULT'
    first = letters[0]
    return first if first in ELEMENTS else 'DEFAULT'


# ---------------------------------------------------------------------------
# Parser
# ---------------------------------------------------------------------------
class PDBParser:
    @staticmethod
    def _safe_float(field):
        try:
            return float(field)
        except (TypeError, ValueError):
            return None

    @staticmethod
    def parse_text(pdb_text, model=None):
        """Backwards compatible helper: returns only the atom list."""
        if pdb_text.lstrip().startswith("data_") or "_atom_site." in pdb_text:
            from .mmcif import parse_mmcif_text
            return parse_mmcif_text(pdb_text, model=model)[0]
        return PDBParser.parse_with_report(pdb_text, model=model)[0]

    @staticmethod
    def parse_with_report(pdb_text, model=None):
        """Parse PDB text.

        ``model``: ``None`` -> first MODEL in the file, ``'all'`` -> every model,
        ``int`` -> that MODEL number.
        """
        report = ParseReport(fmt='pdb')
        atoms = []
        helices, sheets = [], []
        current_model = 1
        seen_models = []
        altloc_choice = {}
        blank_chain_atoms = []
        explicit_chains = set()
        title_lines = []
        exp_lines = []

        for line in pdb_text.splitlines():
            rec = line[0:6].strip()
            if rec == 'HEADER':
                report.classification = line[10:50].strip() if len(line) >= 11 else ""
                report.dep_date = line[50:59].strip() if len(line) >= 51 else ""
                report.structure_id = line[62:66].strip() if len(line) >= 63 else ""
                continue
            if rec == 'TITLE':
                title_lines.append(line[10:].strip() if len(line) >= 11 else "")
                continue
            if rec == 'EXPDTA':
                exp_lines.append(line[10:].strip() if len(line) >= 11 else "")
                continue
            if rec == 'REMARK':
                rem_num = line[6:10].strip()
                if rem_num == '2':
                    m = re.search(r'RESOLUTION\.\s*([0-9]+\.?[0-9]*)\s*ANGSTROMS', line, re.IGNORECASE)
                    if m and report.resolution is None:
                        try:
                            report.resolution = float(m.group(1))
                        except ValueError:
                            pass
                continue
            if rec == 'MODEL':
                try:
                    current_model = int(line[10:14].strip() or line[6:].strip())
                except ValueError:
                    current_model = len(seen_models) + 1
                if current_model not in seen_models:
                    seen_models.append(current_model)
                continue
            if rec == 'HELIX':
                PDBParser._read_helix(line, helices)
                continue
            if rec == 'SHEET':
                PDBParser._read_sheet(line, sheets)
                continue
            if rec not in ("ATOM", "HETATM"):
                continue
            if len(line) < 54:
                report.skipped_short += 1
                continue
            if current_model not in seen_models:
                seen_models.append(current_model)

            wanted = (model == 'all') or (model is None and current_model == (seen_models[0])) \
                or (isinstance(model, int) and current_model == model)
            if not wanted:
                report.skipped_other_models += 1
                continue

            chain_raw = line[21:22]
            resi_str = line[22:26].strip() or "0"
            try:
                resi = int(resi_str)
            except ValueError:
                resi = len(atoms)
                report.bad_resi += 1
            icode = line[26:27].strip()
            res_name = line[17:20].strip().upper() or "UNK"

            alt_loc = line[16:17]
            if alt_loc.strip():
                key = (current_model, chain_raw, resi, icode, res_name)
                if key not in altloc_choice:
                    altloc_choice[key] = alt_loc
                if altloc_choice[key] != alt_loc:
                    report.skipped_altloc += 1
                    continue

            x = PDBParser._safe_float(line[30:38])
            y = PDBParser._safe_float(line[38:46])
            z = PDBParser._safe_float(line[46:54])
            if x is None or y is None or z is None:
                report.skipped_bad_coord += 1
                continue

            raw_name = line[12:16]
            name = raw_name.strip().upper() or "UNK"
            is_het = rec == "HETATM"
            elem = infer_element(raw_name, res_name, is_het, line[76:78] if len(line) >= 78 else "")

            b = PDBParser._safe_float(line[60:66]) if len(line) >= 66 else None
            try:
                serial = int(line[6:11])
            except ValueError:
                serial = len(atoms) + 1

            atom = {
                'is_het': is_het, 'name': name, 'res_name': res_name,
                'chain': chain_raw.strip() or None, 'resi': resi, 'icode': icode,
                'x': x, 'y': y, 'z': z, 'elem': elem,
                'bfactor': 50.0 if b is None else b,
                'model': current_model, 'serial': serial, 'ss': 'C',
            }
            if atom['chain'] is None:
                blank_chain_atoms.append(atom)
            else:
                explicit_chains.add(atom['chain'])
            atoms.append(atom)

        fallback_chain = '_' if 'A' in explicit_chains else 'A'
        for a in blank_chain_atoms:
            a['chain'] = fallback_chain

        if title_lines:
            report.title = " ".join(t for t in title_lines if t).strip()
        if exp_lines:
            report.exp_method = " ".join(e for e in exp_lines if e).strip()

        report.n_models = max(1, len(seen_models))
        report.model_used = seen_models[0] if (model is None and seen_models) else \
            (model if isinstance(model, int) else None)
        PDBParser._finalize(atoms)

        if helices or sheets:
            assign_ss_from_ranges(atoms, helices, sheets)
            report.ss_source = 'file'
        elif atoms:
            if assign_ss_from_ca(atoms):
                report.ss_source = 'heuristic'
        report.n_atoms = len(atoms)
        return atoms, report

    # -- helpers --------------------------------------------------------------
    @staticmethod
    def _read_helix(line, out):
        try:
            out.append((line[19:20].strip() or 'A', int(line[21:25]), int(line[33:37]), 'H'))
        except ValueError:
            pass

    @staticmethod
    def _read_sheet(line, out):
        try:
            out.append((line[21:22].strip() or 'A', int(line[22:26]), int(line[33:37]), 'E'))
        except ValueError:
            pass

    @staticmethod
    def _finalize(atoms):
        """Assign category / is_nucleic / is_ca, grouping per residue *instance*."""
        groups = {}
        for a in atoms:
            res_nuc = a['res_name'] in NUCLEIC_RESIDUES
            if not a['is_het'] or a['res_name'] in AA3TO1 or a['res_name'] in NUCLEIC_RESIDUES:
                a['category'] = 'polymer'
            elif a['res_name'] in WATER_RESIDUES:
                a['category'] = 'solvent'
            else:
                key = (a['model'], a['chain'], a['resi'], a['icode'], a['res_name'])
                groups.setdefault(key, []).append(a)
            a['is_nucleic'] = bool(res_nuc and a.get('category') == 'polymer')
            a['is_ca'] = (a['name'] == 'CA' and a['elem'] == 'C')

        for key, members in groups.items():
            has_carbon = any(m['elem'] == 'C' for m in members)
            res_name = key[4]
            inorganic = (res_name in INORGANIC_RESIDUES) or (not has_carbon and len(members) <= 6)
            cat = 'inorganic' if inorganic else 'organic'
            for m in members:
                m['category'] = cat
                m['is_nucleic'] = False
        for a in atoms:
            if 'category' not in a:           # pragma: no cover - defensive
                a['category'] = 'organic'

    # -- bonds ------------------------------------------------------------------
    @staticmethod
    def find_bonds(atoms, tolerance=0.45):
        """Distance based covalent bond perception using covalent radii.

        Two atoms are bonded when ``0.4 < d < r_i + r_j + tolerance``.  Metals and
        unknown elements never form automatic bonds, atoms of different models are
        never bonded, solvent (water) atoms only bond within their own residue, and
        different chains only bond via inter-chain disulfide (S-S) bridges.
        Returns a list of ``(i, j)`` index tuples.
        """
        n = len(atoms)
        if n < 2:
            return []
        coords = np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)
        tree = cKDTree(coords)
        pairs = tree.query_pairs(r=3.3, output_type='ndarray')
        if len(pairs) == 0:
            return []
        radii = np.array([COVALENT_RADII.get(a['elem'], 0.76) for a in atoms])
        bonding = np.array([a['elem'] not in NON_BONDING_ELEMENTS for a in atoms])
        models = np.array([a.get('model', 1) for a in atoms])
        i, j = pairs[:, 0], pairs[:, 1]
        d = np.linalg.norm(coords[i] - coords[j], axis=1)
        mask = ((d > 0.4) & (d < radii[i] + radii[j] + tolerance)
                & bonding[i] & bonding[j] & (models[i] == models[j]))
        # hydrogens bond only to a single heavy atom: drop H-H pairs
        is_h = np.array([a['elem'] == 'H' for a in atoms])
        mask &= ~(is_h[i] & is_h[j])

        out = []
        for idx_a, idx_b in pairs[mask]:
            a_idx, b_idx = int(idx_a), int(idx_b)
            aa, bb = atoms[a_idx], atoms[b_idx]
            same_res = (
                aa.get('model', 1) == bb.get('model', 1)
                and aa.get('chain') == bb.get('chain')
                and aa.get('resi') == bb.get('resi')
                and aa.get('icode', '') == bb.get('icode', '')
            )
            if (aa.get('category') == 'solvent' or bb.get('category') == 'solvent') and not same_res:
                continue
            if aa.get('chain') != bb.get('chain') and not same_res:
                if not (aa.get('elem') == 'S' and bb.get('elem') == 'S'):
                    continue
            out.append((a_idx, b_idx))
        return out


# ---------------------------------------------------------------------------
# Secondary structure
# ---------------------------------------------------------------------------
def assign_ss_from_ranges(atoms, helices, sheets):
    by_chain = {}
    for chain, start, end, kind in list(helices) + list(sheets):
        by_chain.setdefault(chain, []).append((min(start, end), max(start, end), kind))
    for a in atoms:
        if a['category'] != 'polymer':
            continue
        for start, end, kind in by_chain.get(a['chain'], ()):
            if start <= a['resi'] <= end:
                # helix wins over sheet when ranges overlap
                if a['ss'] != 'H':
                    a['ss'] = kind
                break


def assign_ss_from_ca(atoms, min_run=2):
    """Approximate secondary structure from C-alpha geometry (used when the file
    contains no HELIX/SHEET records, e.g. AlphaFold models).

    Heuristic (not DSSP): helix if d(i,i+3) ~ 5.0 A and d(i,i+2) ~ 5.4 A, strand if
    d(i,i+2) >= 6.0 A and d(i,i+3) >= 9.0 A.  Returns True if anything was labelled.
    """
    chains = {}
    for a in atoms:
        if a['is_ca'] and a['category'] == 'polymer' and not a.get('is_nucleic'):
            chains.setdefault((a['model'], a['chain']), []).append(a)
    labelled = False
    for ca_list in chains.values():
        ca_list.sort(key=lambda a: (a['resi'], a['icode']))
        n = len(ca_list)
        if n < 5:
            continue
        xyz = np.array([[a['x'], a['y'], a['z']] for a in ca_list])
        step = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
        broken = step > 4.5                       # chain break between i and i+1
        d2 = np.full(n, np.nan)
        d3 = np.full(n, np.nan)
        d2[:-2] = np.linalg.norm(xyz[2:] - xyz[:-2], axis=1)
        d3[:-3] = np.linalg.norm(xyz[3:] - xyz[:-3], axis=1)
        helix = np.zeros(n, bool)
        strand = np.zeros(n, bool)
        for i in range(n - 3):
            if broken[i:i + 3].any():
                continue
            if 4.4 <= d3[i] <= 5.7 and 4.9 <= d2[i] <= 6.0:
                helix[i] = True
            elif d2[i] >= 6.0 and d3[i] >= 9.0:
                strand[i] = True

        def runs(flag):
            out, i = [], 0
            while i < n:
                if flag[i]:
                    j = i
                    while j + 1 < n and flag[j + 1]:
                        j += 1
                    if j - i + 1 >= min_run:
                        out.append((i, min(n - 1, j + 3)))
                    i = j + 1
                else:
                    i += 1
            return out

        for lo, hi in runs(strand):
            for a in ca_list[lo:hi + 1]:
                a['ss'] = 'E'
        for lo, hi in runs(helix):
            for a in ca_list[lo:hi + 1]:
                a['ss'] = 'H'
                labelled = True
        labelled = labelled or any(a['ss'] == 'E' for a in ca_list)
    if labelled:
        # propagate residue SS to every atom of the residue
        res_ss = {(a['model'], a['chain'], a['resi'], a['icode']): a['ss']
                  for ca_list in chains.values() for a in ca_list}
        for a in atoms:
            if a['category'] == 'polymer':
                a['ss'] = res_ss.get((a['model'], a['chain'], a['resi'], a['icode']), 'C')
    return labelled


# ---------------------------------------------------------------------------
# Writer
# ---------------------------------------------------------------------------
def format_pdb(atoms):
    """Serialise atoms to PDB text (used for saving the aligned structure).

    ``MODEL``/``ENDMDL`` records are written only when the atom list contains more
    than one model.
    """
    models = []
    for a in atoms:
        m = a.get('model', 1)
        if m not in models:
            models.append(m)
    multi = len(models) > 1

    out = []
    last_model = None
    for k, a in enumerate(atoms, 1):
        m = a.get('model', 1)
        if multi and m != last_model:
            if last_model is not None:
                out.append('ENDMDL')
            out.append(f'MODEL     {m:>4d}')
        last_model = m
        name = a['name']
        elem = a.get('elem', '')
        elem_col = elem if elem != 'DEFAULT' else ''
        name_field = f" {name:<3}" if (len(name) < 4 and len(elem_col) < 2) else f"{name:<4}"
        chain = (a.get('chain') or ' ')[0]
        resi = int(a.get('resi', 0))
        if -999 <= resi <= 9999:
            resi_field = f"{resi:>4d}"
        elif resi > 9999:
            resi_field = f"{resi % 10000:>4d}"
        else:
            resi_field = f"-{abs(resi) % 1000:03d}"
        out.append(
            f"{'HETATM' if a.get('is_het') else 'ATOM  '}{a.get('serial', k) % 100000:>5d} "
            f"{name_field} {a['res_name']:>3} {chain}{resi_field}{a.get('icode', '') or ' '}   "
            f"{a['x']:>8.3f}{a['y']:>8.3f}{a['z']:>8.3f}{1.0:>6.2f}{a.get('bfactor', 0.0):>6.2f}"
            f"          {elem_col:>2}"
        )
    if multi:
        out.append('ENDMDL')
    out.append('END')
    return "\n".join(out) + "\n"
