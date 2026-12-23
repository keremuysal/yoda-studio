"""Fetching structures (RCSB PDB / mmCIF, AlphaFold DB) with a local cache -- Qt-free."""
from __future__ import annotations

import json
import os
import re
import tempfile
from dataclasses import dataclass

import requests

PDB_CODE_RE = re.compile(r'^[0-9][A-Za-z0-9]{3}$')
# Official UniProt accession regex (https://www.uniprot.org/help/accession_numbers)
UNIPROT_RE = re.compile(
    r'^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$')

USER_AGENT = "YodaStudio/1.1"
RCSB_URL = "https://files.rcsb.org/download/{code}.{ext}"
ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"


class FetchError(Exception):
    """User-presentable download error."""


@dataclass
class FetchResult:
    text: str
    label: str            # shown in the UI, e.g. '1CRN' or 'AF-P69905'
    filename: str         # used for format detection ('.pdb' / '.cif')
    source: str           # 'rcsb' | 'alphafold'
    from_cache: bool
    is_alphafold: bool = False


def cache_dir():
    base = os.environ.get('LOCALAPPDATA') or os.path.join(os.path.expanduser('~'), '.cache')
    path = os.path.join(base, 'YodaStudio', 'cache')
    os.makedirs(path, exist_ok=True)
    return path


def classify_code(code):
    """Return ``'pdb'``, ``'uniprot'`` or ``None``."""
    code = (code or '').strip()
    if PDB_CODE_RE.match(code):
        return 'pdb'
    if UNIPROT_RE.match(code.upper()):
        return 'uniprot'
    return None


def _write_atomic(path, text):
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(path), suffix='.part')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8', newline='') as f:
            f.write(text)
        os.replace(tmp, path)
    except Exception:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def _read(path):
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        return f.read()


def _get(url, timeout, session):
    getter = session.get if session is not None else requests.get
    try:
        return getter(url, timeout=timeout, headers={'User-Agent': USER_AGENT})
    except requests.RequestException as e:
        raise FetchError(f"Network error: {e}") from e


def fetch_structure(code, use_cache=True, timeout=20, session=None, cache_path=None):
    """Download a structure by PDB code (``1CRN``) or UniProt accession (AlphaFold DB).

    PDB entries try the legacy ``.pdb`` format first and fall back to ``.cif`` (very
    large structures are only distributed as mmCIF).  Results are cached on disk.
    """
    kind = classify_code(code)
    if kind is None:
        raise FetchError("Enter a 4-character PDB code (e.g. 1CRN) or a UniProt accession "
                         "(e.g. P69905) for AlphaFold DB.")
    root = cache_path or cache_dir()
    os.makedirs(root, exist_ok=True)

    if kind == 'pdb':
        code = code.strip().upper()
        if use_cache:
            for ext in ('pdb', 'cif'):
                p = os.path.join(root, f"{code}.{ext}")
                if os.path.exists(p) and os.path.getsize(p) > 0:
                    return FetchResult(_read(p), code, f"{code}.{ext}", 'rcsb', True)
        for ext in ('pdb', 'cif'):
            r = _get(RCSB_URL.format(code=code, ext=ext), timeout, session)
            if r.status_code == 200 and r.text.strip():
                _write_atomic(os.path.join(root, f"{code}.{ext}"), r.text)
                return FetchResult(r.text, code, f"{code}.{ext}", 'rcsb', False)
            if r.status_code not in (404, 200):
                raise FetchError(f"RCSB returned HTTP {r.status_code} for {code}.")
        raise FetchError(f"PDB entry '{code}' was not found at RCSB.")

    acc = code.strip().upper()
    if use_cache:
        for ext in ('pdb', 'cif'):
            cache_file = os.path.join(root, f"AF-{acc}.{ext}")
            if os.path.exists(cache_file) and os.path.getsize(cache_file) > 0:
                return FetchResult(_read(cache_file), f"AF-{acc}", f"AF-{acc}.{ext}", 'alphafold', True, True)
    r = _get(ALPHAFOLD_API.format(acc=acc), timeout, session)
    if r.status_code == 404:
        raise FetchError(f"No AlphaFold DB prediction for UniProt accession '{acc}'.")
    if r.status_code != 200:
        raise FetchError(f"AlphaFold DB returned HTTP {r.status_code} for {acc}.")
    try:
        entries = r.json()
        entry = entries[0]
        candidates = []
        if entry.get('pdbUrl'):
            candidates.append(('pdb', entry['pdbUrl']))
        if entry.get('cifUrl'):
            candidates.append(('cif', entry['cifUrl']))
        if not candidates:
            raise KeyError('pdbUrl')
    except (ValueError, KeyError, IndexError, TypeError, json.JSONDecodeError) as e:
        raise FetchError(f"Unexpected AlphaFold DB response for {acc}.") from e
    last_status = 0
    for ext, model_url in candidates:
        r2 = _get(model_url, timeout, session)
        last_status = r2.status_code
        if r2.status_code == 200 and r2.text.strip():
            cache_file = os.path.join(root, f"AF-{acc}.{ext}")
            _write_atomic(cache_file, r2.text)
            return FetchResult(r2.text, f"AF-{acc}", f"AF-{acc}.{ext}", 'alphafold', False, True)
    raise FetchError(f"Could not download AlphaFold model file (HTTP {last_status}).")
