"""Structure parsing (PDB + mmCIF), secondary structure, bond perception and PDB writing.

Everything here is Qt-free so it can be unit-tested without a GUI.

Atom dictionaries use these keys::

    is_het, name, is_ca, res_name, chain, resi (int), icode, x, y, z,
    elem, bfactor, category ('polymer'|'organic'|'inorganic'|'solvent'),
    model, serial, ss ('H'|'E'|'C'), is_nucleic
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .constants import (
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

        for line in pdb_text.splitlines():
            rec = line[0:6].strip()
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
            if not a['is_het'] or a['res_name'] in AA3TO1:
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
# mmCIF
# ---------------------------------------------------------------------------
_CIF_TOKEN = re.compile(r"'(?:[^']|'(?!\s|$))*'|\"(?:[^\"]|\"(?!\s|$))*\"|\S+")


def _cif_tokens(line):
    out = []
    for tok in _CIF_TOKEN.findall(line):
        if len(tok) >= 2 and tok[0] == tok[-1] and tok[0] in "'\"":
            tok = tok[1:-1]
        out.append(tok)
    return out


def _read_cif_category(lines, prefix):
    """Return a list of row dicts for the category ``prefix`` (e.g. ``_atom_site``).
    Supports both ``loop_`` tables and single ``key value`` blocks."""
    n = len(lines)
    i = 0
    while i < n:
        line = lines[i].strip()
        if line == 'loop_':
            j = i + 1
            cols = []
            while j < n and lines[j].strip().startswith('_'):
                cols.append(lines[j].strip().split()[0])
                j += 1
            if cols and cols[0].startswith(prefix + '.'):
                names = [c[len(prefix) + 1:] for c in cols]
                rows, buf = [], []
                while j < n:
                    s = lines[j].strip()
                    if not s or s.startswith('#'):
                        if s.startswith('#'):
                            break
                        j += 1
                        continue
                    if s.startswith('_') or s == 'loop_' or s.startswith('data_'):
                        break
                    if s.startswith(';'):          # multi-line text field -> take as single token
                        text = [s[1:]]
                        j += 1
                        while j < n and not lines[j].startswith(';'):
                            text.append(lines[j].rstrip())
                            j += 1
                        buf.append(' '.join(text).strip())
                        j += 1
                    else:
                        buf.extend(_cif_tokens(s))
                        j += 1
                    while len(buf) >= len(names):
                        rows.append(dict(zip(names, buf[:len(names)])))
                        buf = buf[len(names):]
                return rows
            i = j
            continue
        if line.startswith(prefix + '.'):          # key-value form (one row)
            row = {}
            while i < n and lines[i].strip().startswith(prefix + '.'):
                toks = _cif_tokens(lines[i].strip())
                key = toks[0][len(prefix) + 1:]
                if len(toks) > 1:
                    row[key] = toks[1]
                i += 1
            return [row]
        i += 1
    return []


def parse_mmcif_text(text, model=None):
    """Parse the ``_atom_site`` table of an mmCIF file into the common atom format.

    Uses author chain / residue numbering (``auth_asym_id`` / ``auth_seq_id``) so that
    selections match what PDB-format files and papers use.
    """
    lines = text.splitlines()
    report = ParseReport(fmt='mmcif')
    rows = _read_cif_category(lines, '_atom_site')
    if not rows:
        return [], report

    atoms = []
    seen_models = []
    altloc_choice = {}
    for r in rows:
        try:
            x, y, z = float(r['Cartn_x']), float(r['Cartn_y']), float(r['Cartn_z'])
        except (KeyError, ValueError):
            report.skipped_bad_coord += 1
            continue
        try:
            mnum = int(r.get('pdbx_PDB_model_num', '1'))
        except ValueError:
            mnum = 1
        if mnum not in seen_models:
            seen_models.append(mnum)
        wanted = (model == 'all') or (model is None and mnum == seen_models[0]) \
            or (isinstance(model, int) and mnum == model)
        if not wanted:
            report.skipped_other_models += 1
            continue

        chain = r.get('auth_asym_id', r.get('label_asym_id', 'A'))
        try:
            resi = int(r.get('auth_seq_id', r.get('label_seq_id', '0')))
        except ValueError:
            resi = 0
            report.bad_resi += 1
        icode = r.get('pdbx_PDB_ins_code', '?')
        icode = '' if icode in ('?', '.') else icode
        res_name = r.get('auth_comp_id', r.get('label_comp_id', 'UNK')).upper()
        alt = r.get('label_alt_id', '.')
        if alt not in ('.', '?'):
            key = (mnum, chain, resi, icode, res_name)
            altloc_choice.setdefault(key, alt)
            if altloc_choice[key] != alt:
                report.skipped_altloc += 1
                continue
        name = r.get('auth_atom_id', r.get('label_atom_id', 'UNK')).strip('"').upper()
        is_het = r.get('group_PDB', 'ATOM') == 'HETATM'
        col_elem = r.get('type_symbol', '')
        elem = infer_element(name.rjust(4) if len(name) < 4 else name, res_name, is_het, col_elem)
        try:
            b = float(r.get('B_iso_or_equiv', '50'))
        except ValueError:
            b = 50.0
        try:
            serial = int(r.get('id', len(atoms) + 1))
        except ValueError:
            serial = len(atoms) + 1
        atoms.append({
            'is_het': is_het, 'name': name, 'res_name': res_name, 'chain': chain,
            'resi': resi, 'icode': icode, 'x': x, 'y': y, 'z': z, 'elem': elem,
            'bfactor': b, 'model': mnum, 'serial': serial, 'ss': 'C',
        })

    report.n_models = max(1, len(seen_models))
    report.model_used = seen_models[0] if (model is None and seen_models) else \
        (model if isinstance(model, int) else None)
    PDBParser._finalize(atoms)

    helices, sheets = [], []
    for row in _read_cif_category(lines, '_struct_conf'):
        if str(row.get('conf_type_id', '')).upper().startswith('HELX'):
            try:
                helices.append((row['beg_auth_asym_id'], int(row['beg_auth_seq_id']),
                                int(row['end_auth_seq_id']), 'H'))
            except (KeyError, ValueError):
                pass
    for row in _read_cif_category(lines, '_struct_sheet_range'):
        try:
            sheets.append((row['beg_auth_asym_id'], int(row['beg_auth_seq_id']),
                           int(row['end_auth_seq_id']), 'E'))
        except (KeyError, ValueError):
            pass
    if helices or sheets:
        assign_ss_from_ranges(atoms, helices, sheets)
        report.ss_source = 'file'
    elif atoms and assign_ss_from_ca(atoms):
        report.ss_source = 'heuristic'
    report.n_atoms = len(atoms)
    return atoms, report


def parse_structure_text(text, filename_hint="", model=None):
    """Detect PDB vs mmCIF by content / file name and parse."""
    hint = filename_hint.lower()
    looks_cif = hint.endswith(('.cif', '.mmcif')) or text.lstrip().startswith('data_') \
        or '_atom_site.' in text[:200000]
    if looks_cif and not text.lstrip().startswith(('ATOM', 'HETATM', 'HEADER', 'REMARK', 'MODEL')):
        return parse_mmcif_text(text, model=model)
    return PDBParser.parse_with_report(text, model=model)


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


# ---------------------------------------------------------------------------
# Biophysical & Structural Analysis
# ---------------------------------------------------------------------------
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
                res_map[key] = rname[-1]
            else:
                res_map[key] = 'X'
    return {
        ch: "".join(res_map[k] for k in sorted(res_map))
        for ch in sorted(by_chain)
    }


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
            # Classify into favored / allowed / outlier Ramachandran basins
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
    poly_tree = cKDTree(poly_coords)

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


def analyze_structure(atoms, bonds=None) -> dict:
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

    # Secondary structure per unique polymer residue in the first model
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
    }

