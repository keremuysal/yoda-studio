"""MDL SDF / Molfile (V2000 & V3000) writer (Qt-free, VTK-free)."""
from __future__ import annotations

from .pdb import PDBParser


def _clean_elem(atom: dict) -> str:
    elem = (atom.get("elem") or "").strip()
    if not elem or elem.upper() == "DEFAULT":
        return "C"
    if len(elem) == 1:
        return elem.upper()
    return elem[0].upper() + elem[1:].lower()


def _normalize_bonds(atoms: list[dict], bonds=None) -> list[tuple[int, int, int]]:
    n = len(atoms)
    if bonds is None:
        raw_bonds = PDBParser.find_bonds(atoms) if n > 1 else []
    else:
        raw_bonds = bonds
    seen: set[tuple[int, int]] = set()
    out: list[tuple[int, int, int]] = []
    for b in raw_bonds:
        if len(b) >= 3:
            i, j, order = int(b[0]), int(b[1]), int(b[2])
        else:
            i, j, order = int(b[0]), int(b[1]), 1
        if i == j or not (0 <= i < n and 0 <= j < n):
            continue
        key = (i, j) if i < j else (j, i)
        if key in seen:
            continue
        seen.add(key)
        order = order if 1 <= order <= 4 else 1
        out.append((key[0], key[1], order))
    return out


def format_sdf(atoms: list[dict], bonds=None, title: str = "YodaStudio") -> str:
    """Serialize atoms (and optional bonds) to MDL SDF (V2000, or V3000 if >999 atoms/bonds)."""
    norm_bonds = _normalize_bonds(atoms, bonds)
    n_atoms = len(atoms)
    n_bonds = len(norm_bonds)
    clean_title = (title or "YodaStudio").replace("\r", " ").replace("\n", " ")[:80]

    lines = [
        clean_title,
        "  YodaStudio          3D",
        "",
    ]

    if n_atoms <= 999 and n_bonds <= 999:
        lines.append(f"{n_atoms:>3d}{n_bonds:>3d}  0  0  0  0  0  0  0  0999 V2000")
        for a in atoms:
            x = float(a.get("x", 0.0))
            y = float(a.get("y", 0.0))
            z = float(a.get("z", 0.0))
            elem = _clean_elem(a)
            lines.append(
                f"{x:>10.4f}{y:>10.4f}{z:>10.4f} {elem:<3s} 0  0  0  0  0  0  0  0  0  0  0  0"
            )
        for i, j, order in norm_bonds:
            lines.append(f"{i + 1:>3d}{j + 1:>3d}{order:>3d}  0  0  0  0")
        lines.append("M  END")
    else:
        lines.append("  0  0  0  0  0  0  0  0  0  0999 V3000")
        lines.append("M  V30 BEGIN CTAB")
        lines.append(f"M  V30 COUNTS {n_atoms} {n_bonds} 0 0 0")
        lines.append("M  V30 BEGIN ATOM")
        for idx, a in enumerate(atoms, 1):
            x = float(a.get("x", 0.0))
            y = float(a.get("y", 0.0))
            z = float(a.get("z", 0.0))
            elem = _clean_elem(a)
            lines.append(f"M  V30 {idx} {elem} {x:.4f} {y:.4f} {z:.4f} 0")
        lines.append("M  V30 END ATOM")
        lines.append("M  V30 BEGIN BOND")
        for b_idx, (i, j, order) in enumerate(norm_bonds, 1):
            lines.append(f"M  V30 {b_idx} {order} {i + 1} {j + 1}")
        lines.append("M  V30 END BOND")
        lines.append("M  V30 END CTAB")
        lines.append("M  END")

    lines.append("$$$$")
    return "\n".join(lines) + "\n"
