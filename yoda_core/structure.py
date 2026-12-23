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
    NUC3TO1, NUCLEIC_RESIDUES, WATER_RESIDUES,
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
    rows_all = []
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
            while i < n:
                s_raw = lines[i].strip()
                if not s_raw or s_raw.startswith('#'):
                    i += 1
                    continue
                if not s_raw.startswith(prefix + '.'):
                    break
                toks = _cif_tokens(s_raw)
                key = toks[0][len(prefix) + 1:]
                val = None
                if len(toks) > 1:
                    val = toks[1]
                else:
                    j = i + 1
                    while j < n and (not lines[j].strip() or lines[j].strip().startswith('#')):
                        j += 1
                    if j < n:
                        s_next = lines[j].strip()
                        if s_next.startswith(';'):
                            text = [s_next[1:]]
                            j += 1
                            while j < n and not lines[j].startswith(';'):
                                text.append(lines[j].rstrip())
                                j += 1
                            val = ' '.join(text).strip()
                            i = j
                        elif not s_next.startswith('_') and s_next != 'loop_':
                            if s_next.startswith(("'", '"')):
                                next_toks = _cif_tokens(s_next)
                                if next_toks:
                                    val = next_toks[0]
                            else:
                                val = s_next.strip()
                            i = j
                if val is not None:
                    row[key] = val
                i += 1
            if row:
                rows_all.append(row)
            continue
        i += 1
    return rows_all


def _cif_val(row, *keys, default=''):
    """Return the first non-missing (not '?' / '.' / '') value for ``keys`` in an mmCIF row."""
    for k in keys:
        v = row.get(k)
        if v is not None and v not in ('?', '.', ''):
            return v
    return default


_MMCIF_META_CATEGORIES = frozenset({
    '_struct_conf',
    '_struct_sheet_range',
    '_struct',
    '_exptl',
    '_refine',
    '_em_3d_reconstruction',
    '_reflns',
    '_entry',
    '_struct_keywords',
    '_database_PDB_rev',
})
_MMCIF_ALL_CATEGORIES = _MMCIF_META_CATEGORIES | {'_atom_site'}


def _tok_val(toks, idx1, idx2=None, default=''):
    """Return the first non-missing token at ``idx1`` or ``idx2`` (mmCIF '?'/'.' fallback)."""
    if idx1 is not None:
        v = toks[idx1]
        if v and v != '?' and v != '.':
            return v
    if idx2 is not None:
        v = toks[idx2]
        if v and v != '?' and v != '.':
            return v
    return default


def _append_atom_from_tokens(
    toks, col_idx, model, atoms, seen_models, altloc_choice, report
):
    """Parse one ``_atom_site`` token row into ``atoms`` without per-row dict allocation."""
    ix, iy, iz = col_idx[0], col_idx[1], col_idx[2]
    if ix is None or iy is None or iz is None:
        report.skipped_bad_coord += 1
        return
    try:
        x = float(toks[ix])
        y = float(toks[iy])
        z = float(toks[iz])
    except ValueError:
        report.skipped_bad_coord += 1
        return

    i_model = col_idx[3]
    if i_model is not None:
        try:
            mnum = int(toks[i_model])
        except ValueError:
            mnum = 1
    else:
        mnum = 1

    if mnum not in seen_models:
        seen_models.append(mnum)
    wanted = (
        (model == 'all')
        or (model is None and mnum == seen_models[0])
        or (isinstance(model, int) and mnum == model)
    )
    if not wanted:
        report.skipped_other_models += 1
        return

    chain = _tok_val(toks, col_idx[4], col_idx[5], 'A')
    resi_str = _tok_val(toks, col_idx[6], col_idx[7], '0')
    try:
        resi = int(resi_str)
    except ValueError:
        resi = 0
        report.bad_resi += 1

    i_icode = col_idx[8]
    icode = toks[i_icode] if i_icode is not None else '?'
    if icode == '?' or icode == '.':
        icode = ''

    res_name = _tok_val(toks, col_idx[9], col_idx[10], 'UNK').upper()

    i_alt = col_idx[11]
    alt = toks[i_alt] if i_alt is not None else '.'
    if alt != '.' and alt != '?':
        key = (mnum, chain, resi, icode, res_name)
        chosen = altloc_choice.get(key)
        if chosen is None:
            altloc_choice[key] = alt
        elif chosen != alt:
            report.skipped_altloc += 1
            return

    name = _tok_val(toks, col_idx[12], col_idx[13], 'UNK').strip('"').upper()
    i_group = col_idx[14]
    is_het = (toks[i_group] == 'HETATM') if i_group is not None else False
    col_elem = _tok_val(toks, col_idx[15], None, '')
    elem = infer_element(name.rjust(4) if len(name) < 4 else name, res_name, is_het, col_elem)

    i_bfac = col_idx[16]
    if i_bfac is not None:
        try:
            b = float(toks[i_bfac])
        except ValueError:
            b = 50.0
    else:
        b = 50.0

    i_id = col_idx[17]
    if i_id is not None:
        try:
            serial = int(toks[i_id])
        except ValueError:
            serial = len(atoms) + 1
    else:
        serial = len(atoms) + 1

    atoms.append({
        'is_het': is_het, 'name': name, 'res_name': res_name, 'chain': chain,
        'resi': resi, 'icode': icode, 'x': x, 'y': y, 'z': z, 'elem': elem,
        'bfactor': b, 'model': mnum, 'serial': serial, 'ss': 'C',
    })


def _single_pass_cif_dispatch(lines, model, report):
    """Single-pass mmCIF dispatcher for ``_atom_site`` and metadata categories.

    Streams ``_atom_site`` loop rows directly into atom dicts with a ``str.split()``
    fast path for unquoted lines, skips unwanted categories, and preserves ``#``
    comment handling and ``?``/``.`` -> ``label_*`` fallback.
    """
    n = len(lines)
    i = 0
    atoms = []
    seen_models = []
    altloc_choice = {}
    atom_site_loaded = False
    categories: dict[str, list[dict[str, str]]] = {cat: [] for cat in _MMCIF_ALL_CATEGORIES}
    loop_seen: set[str] = set()

    while i < n:
        line = lines[i].strip()
        if not line or line[0] == '#':
            i += 1
            continue

        if line == 'loop_':
            j = i + 1
            cols = []
            while j < n:
                cs = lines[j].strip()
                if not cs or cs[0] == '#':
                    j += 1
                    continue
                if cs[0] == '_':
                    cols.append(cs.split()[0])
                    j += 1
                else:
                    break

            if not cols:
                i = j
                continue

            dot = cols[0].find('.')
            prefix = cols[0][:dot] if dot > 0 else ''

            if prefix not in _MMCIF_ALL_CATEGORIES or prefix in loop_seen:
                # Skip unwanted or duplicate loop_ category body in O(lines) without regex
                while j < n:
                    s = lines[j].strip()
                    if not s or s[0] == '#':
                        j += 1
                        continue
                    if s[0] == ';':
                        j += 1
                        while j < n and not lines[j].startswith(';'):
                            j += 1
                        j += 1
                        continue
                    if s[0] == '_' or s == 'loop_' or s.startswith('data_'):
                        break
                    j += 1
                i = j
                continue

            loop_seen.add(prefix)
            names = [c[len(prefix) + 1:] for c in cols]
            ncols = len(names)

            if prefix == '_atom_site':
                atom_site_loaded = True
                nmap = {nm: idx for idx, nm in enumerate(names)}
                col_idx = (
                    nmap.get('Cartn_x'),
                    nmap.get('Cartn_y'),
                    nmap.get('Cartn_z'),
                    nmap.get('pdbx_PDB_model_num'),
                    nmap.get('auth_asym_id'),
                    nmap.get('label_asym_id'),
                    nmap.get('auth_seq_id'),
                    nmap.get('label_seq_id'),
                    nmap.get('pdbx_PDB_ins_code'),
                    nmap.get('auth_comp_id'),
                    nmap.get('label_comp_id'),
                    nmap.get('label_alt_id'),
                    nmap.get('auth_atom_id'),
                    nmap.get('label_atom_id'),
                    nmap.get('group_PDB'),
                    nmap.get('type_symbol'),
                    nmap.get('B_iso_or_equiv'),
                    nmap.get('id'),
                )
                buf = []
                while j < n:
                    raw = lines[j]
                    s = raw.strip()
                    if not s or s[0] == '#':
                        j += 1
                        continue
                    c0 = s[0]
                    if c0 == '_' or s == 'loop_' or s.startswith('data_'):
                        break
                    if c0 == ';':
                        text_parts = [s[1:]]
                        j += 1
                        while j < n and not lines[j].startswith(';'):
                            text_parts.append(lines[j].rstrip())
                            j += 1
                        buf.append(' '.join(text_parts).strip())
                        j += 1
                    elif not buf and "'" not in s and '"' not in s:
                        toks = s.split()
                        j += 1
                        if len(toks) == ncols:
                            _append_atom_from_tokens(
                                toks, col_idx, model, atoms, seen_models, altloc_choice, report
                            )
                            continue
                        buf.extend(toks)
                    else:
                        if "'" not in s and '"' not in s:
                            buf.extend(s.split())
                        else:
                            buf.extend(_cif_tokens(s))
                        j += 1

                    while len(buf) >= ncols:
                        _append_atom_from_tokens(
                            buf[:ncols], col_idx, model, atoms, seen_models, altloc_choice, report
                        )
                        buf = buf[ncols:]
                i = j
                continue

            # Other wanted metadata loop_ category
            rows = categories[prefix]
            buf = []
            while j < n:
                s = lines[j].strip()
                if not s or s[0] == '#':
                    j += 1
                    continue
                c0 = s[0]
                if c0 == '_' or s == 'loop_' or s.startswith('data_'):
                    break
                if c0 == ';':
                    text_parts = [s[1:]]
                    j += 1
                    while j < n and not lines[j].startswith(';'):
                        text_parts.append(lines[j].rstrip())
                        j += 1
                    buf.append(' '.join(text_parts).strip())
                    j += 1
                else:
                    if "'" not in s and '"' not in s:
                        buf.extend(s.split())
                    else:
                        buf.extend(_cif_tokens(s))
                    j += 1
                while len(buf) >= ncols:
                    rows.append(dict(zip(names, buf[:ncols])))
                    buf = buf[ncols:]
            i = j
            continue

        if line[0] == '_':
            dot = line.find('.')
            prefix = line[:dot] if dot > 0 else ''
            if prefix in _MMCIF_ALL_CATEGORIES:
                pref_dot = prefix + '.'
                pref_len = len(pref_dot)
                row = {}
                while i < n:
                    s_raw = lines[i].strip()
                    if not s_raw or s_raw[0] == '#':
                        i += 1
                        continue
                    if not s_raw.startswith(pref_dot):
                        break
                    toks = _cif_tokens(s_raw)
                    key = toks[0][pref_len:]
                    val = None
                    if len(toks) > 1:
                        val = toks[1]
                    else:
                        j = i + 1
                        while j < n and (not lines[j].strip() or lines[j].strip().startswith('#')):
                            j += 1
                        if j < n:
                            s_next = lines[j].strip()
                            if s_next.startswith(';'):
                                text_parts = [s_next[1:]]
                                j += 1
                                while j < n and not lines[j].startswith(';'):
                                    text_parts.append(lines[j].rstrip())
                                    j += 1
                                val = ' '.join(text_parts).strip()
                                i = j
                            elif not s_next.startswith('_') and s_next != 'loop_' and not s_next.startswith('data_'):
                                if s_next.startswith(("'", '"')):
                                    next_toks = _cif_tokens(s_next)
                                    if next_toks:
                                        val = next_toks[0]
                                else:
                                    val = s_next.strip()
                                i = j
                    if val is not None:
                        row[key] = val
                    i += 1
                if row:
                    categories[prefix].append(row)
                continue

            # Unwanted key-value tag: skip and also skip any following semicolon text block
            i += 1
            if i < n and lines[i].startswith(';'):
                i += 1
                while i < n and not lines[i].startswith(';'):
                    i += 1
                i += 1
            continue

        if line[0] == ';':
            i += 1
            while i < n and not lines[i].startswith(';'):
                i += 1
            i += 1
            continue

        i += 1

    # Handle rare key-value _atom_site blocks (single-atom mmCIF without loop_)
    if not atom_site_loaded and categories['_atom_site']:
        for r in categories['_atom_site']:
            names = list(r.keys())
            toks = [r[k] for k in names]
            nmap = {nm: idx for idx, nm in enumerate(names)}
            col_idx = (
                nmap.get('Cartn_x'),
                nmap.get('Cartn_y'),
                nmap.get('Cartn_z'),
                nmap.get('pdbx_PDB_model_num'),
                nmap.get('auth_asym_id'),
                nmap.get('label_asym_id'),
                nmap.get('auth_seq_id'),
                nmap.get('label_seq_id'),
                nmap.get('pdbx_PDB_ins_code'),
                nmap.get('auth_comp_id'),
                nmap.get('label_comp_id'),
                nmap.get('label_alt_id'),
                nmap.get('auth_atom_id'),
                nmap.get('label_atom_id'),
                nmap.get('group_PDB'),
                nmap.get('type_symbol'),
                nmap.get('B_iso_or_equiv'),
                nmap.get('id'),
            )
            _append_atom_from_tokens(
                toks, col_idx, model, atoms, seen_models, altloc_choice, report
            )

    return atoms, seen_models, categories


def parse_mmcif_text(text, model=None):
    """Parse the ``_atom_site`` table and metadata of an mmCIF file in a single pass.

    Uses author chain / residue numbering (``auth_asym_id`` / ``auth_seq_id``) with
    ``label_*`` fallback for ``'?'``/``'.'`` values so selections match PDB files.
    """
    lines = text.splitlines()
    report = ParseReport(fmt='mmcif')
    atoms, seen_models, categories = _single_pass_cif_dispatch(lines, model, report)
    if not atoms and report.skipped_bad_coord == 0 and report.skipped_other_models == 0:
        return [], report

    report.n_models = max(1, len(seen_models))
    report.model_used = seen_models[0] if (model is None and seen_models) else \
        (model if isinstance(model, int) else None)
    PDBParser._finalize(atoms)

    helices, sheets = [], []
    for row in categories['_struct_conf']:
        if str(row.get('conf_type_id', '')).upper().startswith('HELX'):
            try:
                ch_h = _cif_val(row, 'beg_auth_asym_id', 'beg_label_asym_id')
                s_h = _cif_val(row, 'beg_auth_seq_id', 'beg_label_seq_id')
                e_h = _cif_val(row, 'end_auth_seq_id', 'end_label_seq_id')
                if ch_h and s_h and e_h:
                    helices.append((ch_h, int(s_h), int(e_h), 'H'))
            except (KeyError, ValueError):
                pass
    for row in categories['_struct_sheet_range']:
        try:
            ch_e = _cif_val(row, 'beg_auth_asym_id', 'beg_label_asym_id')
            s_e = _cif_val(row, 'beg_auth_seq_id', 'beg_label_seq_id')
            e_e = _cif_val(row, 'end_auth_seq_id', 'end_label_seq_id')
            if ch_e and s_e and e_e:
                sheets.append((ch_e, int(s_e), int(e_e), 'E'))
        except (KeyError, ValueError):
            pass
    if helices or sheets:
        assign_ss_from_ranges(atoms, helices, sheets)
        report.ss_source = 'file'
    elif atoms and assign_ss_from_ca(atoms):
        report.ss_source = 'heuristic'

    # Extract metadata for ParseReport
    for sr in categories['_struct']:
        if 'title' in sr and sr['title']:
            report.title = sr['title'].strip("'\" \t\r\n")
            break
    for er in categories['_exptl']:
        if 'method' in er and er['method']:
            report.exp_method = er['method'].strip("'\" \t\r\n")
            break
    for rr in categories['_refine']:
        for rk in ('ls_d_res_high', 'd_res_high'):
            if rk in rr:
                try:
                    report.resolution = float(rr[rk])
                    break
                except (ValueError, TypeError):
                    pass
        if report.resolution is not None:
            break
    if report.resolution is None:
        for em in categories['_em_3d_reconstruction']:
            if 'resolution' in em:
                try:
                    report.resolution = float(em['resolution'])
                    break
                except (ValueError, TypeError):
                    pass
    if report.resolution is None:
        for rf in categories['_reflns']:
            if 'd_resolution_high' in rf:
                try:
                    report.resolution = float(rf['d_resolution_high'])
                    break
                except (ValueError, TypeError):
                    pass
    for en in categories['_entry']:
        if 'id' in en and en['id']:
            report.structure_id = en['id'].strip("'\" \t\r\n")
            break
    for kw in categories['_struct_keywords']:
        if 'pdbx_keywords' in kw and kw['pdbx_keywords']:
            report.classification = kw['pdbx_keywords'].strip("'\" \t\r\n")
            break
    for rv in categories['_database_PDB_rev']:
        if 'date_original' in rv and rv['date_original']:
            report.dep_date = rv['date_original'].strip("'\" \t\r\n")
            break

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


# ---------------------------------------------------------------------------
# Geometric Measurements (Distance, Angle, Dihedral)
# ---------------------------------------------------------------------------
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
    from .sasa import compute_sasa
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
        'interactions': interactions if interactions is not None else detect_non_covalent_interactions(atoms),
        'sasa': sasa if sasa is not None else compute_sasa(atoms),
    }

