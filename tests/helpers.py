"""Shared helpers for building synthetic PDB text in tests."""
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


def atom_line(serial, name, res, chain, resi, x, y, z, elem='', het=False, b=20.0,
              alt=' ', icode=' ', occ=1.0):
    name_f = f" {name:<3}" if (len(name) < 4 and len(elem) < 2) else f"{name:<4}"
    rec = 'HETATM' if het else 'ATOM  '
    return (f"{rec}{serial:>5d} {name_f}{alt}{res:>3} {chain}{resi:>4d}{icode}   "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{occ:>6.2f}{b:>6.2f}          {elem:>2}")


AA_CYCLE = ["ALA", "GLY", "SER", "LEU", "VAL", "LYS", "GLU", "ASP", "THR", "ILE",
            "PRO", "PHE", "TYR", "ARG", "ASN", "GLN", "HIS", "MET", "TRP", "CYS"]


def helix_ca(n, phase=0.0):
    """CA trace of an ideal alpha helix (3.8 A CA-CA)."""
    pts = []
    for i in range(n):
        ang = math.radians(100.0 * i) + phase
        pts.append((2.3 * math.cos(ang), 2.3 * math.sin(ang), 1.5 * i))
    return pts


def wavy_ca(n, seed=1):
    """A non-symmetric chain of CA positions with ~3.8 A steps (random walk, no clashes needed)."""
    import random
    rnd = random.Random(seed)
    x = y = z = 0.0
    pts = [(x, y, z)]
    for _ in range(n - 1):
        while True:
            dx, dy, dz = rnd.gauss(0, 1), rnd.gauss(0, 1), rnd.gauss(0, 1)
            L = math.sqrt(dx * dx + dy * dy + dz * dz)
            if L > 1e-3:
                break
        x, y, z = x + 3.8 * dx / L, y + 3.8 * dy / L, z + 3.8 * dz / L
        pts.append((x, y, z))
    return pts


def ca_pdb(coords, chain='A', residues=None, start=1, serial0=1):
    lines = []
    for k, (x, y, z) in enumerate(coords):
        res = residues[k] if residues else AA_CYCLE[k % len(AA_CYCLE)]
        lines.append(atom_line(serial0 + k, 'CA', res, chain, start + k, x, y, z, elem='C'))
    return "\n".join(lines) + "\n"
