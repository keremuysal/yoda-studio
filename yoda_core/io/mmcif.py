"""Single-pass mmCIF parser and auto-detecting structure dispatcher (Qt-free, VTK-free)."""
from __future__ import annotations

import re

from .pdb import (
    PDBParser,
    ParseReport,
    assign_ss_from_ca,
    assign_ss_from_ranges,
    infer_element,
)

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


def _cif_quote(val) -> str:
    """Format a single mmCIF token, quoting if whitespace or reserved characters appear."""
    s = str(val).strip() if val is not None else ""
    if not s:
        return "?"
    needs_quote = (
        any(ch.isspace() for ch in s)
        or s[0] in ("'", '"', "_", "#", "$", "[", "]", ";")
        or ("'" in s)
        or ('"' in s)
    )
    if not needs_quote:
        return s
    if "'" not in s:
        return f"'{s}'"
    if '"' not in s:
        return f'"{s}"'
    return "'" + s.replace("'", "") + "'"


def format_mmcif(atoms: list[dict], entry_id: str = "YODA") -> str:
    """Serialize atoms to mmCIF text without column-width limits.

    Supports >99,999 atoms and multi-character chain identifiers without
    truncation or overflow, and round-trips through ``parse_mmcif_text``.
    """
    eid = re.sub(r"\s+", "_", (entry_id or "YODA").strip()) or "YODA"
    out = [
        f"data_{eid}",
        "#",
        f"_entry.id {eid}",
        "#",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_atom_id",
        "_atom_site.pdbx_PDB_model_num",
    ]
    for k, a in enumerate(atoms, 1):
        group = "HETATM" if a.get("is_het") else "ATOM"
        raw_serial = a.get("serial")
        try:
            serial = int(raw_serial) if raw_serial is not None else k
        except (TypeError, ValueError):
            serial = k
        if serial <= 0:
            serial = k
        elem = (a.get("elem") or "").strip().upper()
        if not elem or elem == "DEFAULT":
            elem = "X"
        name = _cif_quote(a.get("name") or elem)
        res_name = _cif_quote(a.get("res_name") or "UNK")
        chain = _cif_quote((a.get("chain") or "A").strip() or "A")
        try:
            resi = int(a.get("resi", 1))
        except (TypeError, ValueError):
            resi = 1
        icode = (a.get("icode") or "").strip() or "?"
        x = float(a.get("x", 0.0))
        y = float(a.get("y", 0.0))
        z = float(a.get("z", 0.0))
        occ = float(a.get("occupancy", 1.0))
        bfac = float(a.get("bfactor", 0.0))
        try:
            model_num = int(a.get("model", 1))
        except (TypeError, ValueError):
            model_num = 1
        out.append(
            f"{group} {serial} {elem} {name} . {res_name} {chain} 1 {resi} {icode} "
            f"{x:.3f} {y:.3f} {z:.3f} {occ:.2f} {bfac:.2f} "
            f"{resi} {res_name} {chain} {name} {model_num}"
        )
    out.append("#")
    return "\n".join(out) + "\n"
