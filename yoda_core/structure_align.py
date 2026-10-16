"""3D structural superposition (Kabsch) -- Qt-free.

Pipeline for every candidate chain pair:

1. residue-level sequence alignment (one-letter codes, BLOSUM62) gives initial pairs,
2. Kabsch superposition with iterative outlier rejection (sigma clipping),
3. optional structure-based refinement (TM-align style dynamic programming on the
   current superposition) which is accepted only if the TM-score improves,
4. candidate chain pairs are ranked by TM-score (normalised by the length of chain A),
   not by raw RMSD, so a tiny well-fitting fragment cannot beat a good full-length fit.

Conventions: coordinates are row vectors; the transform is ``X' = X @ R + t``.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .alignment import SequenceAligner, _gotoh
from .constants import AA3TO1, NUC3TO1


# ---------------------------------------------------------------------------
# Math
# ---------------------------------------------------------------------------
def kabsch(P, Q):
    """Optimal rigid transform mapping ``P`` onto ``Q`` (both ``(N, 3)``).

    Returns ``(R, t)`` such that ``P @ R + t ~= Q`` and ``det(R) = +1``.
    """
    P = np.asarray(P, float)
    Q = np.asarray(Q, float)
    cP, cQ = P.mean(axis=0), Q.mean(axis=0)
    H = (P - cP).T @ (Q - cQ)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(U @ Vt))
    if d == 0:
        d = 1.0
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    t = cQ - cP @ R
    return R, t


def rmsd(P, Q):
    P, Q = np.asarray(P, float), np.asarray(Q, float)
    return float(np.sqrt(((P - Q) ** 2).sum() / len(P)))


def tm_d0(length):
    """TM-score distance scale d0(L) (Zhang & Skolnick 2004)."""
    if length <= 21:
        return 0.5
    return max(0.5, 1.24 * (length - 15) ** (1.0 / 3.0) - 1.8)


def tm_score(distances, length):
    d0 = tm_d0(length)
    return float(np.sum(1.0 / (1.0 + (np.asarray(distances) / d0) ** 2)) / max(1, length))


def fit_with_rejection(P, Q, cycles=5, cutoff=2.0, min_pairs=3):
    """Kabsch with iterative outlier rejection.

    A pair is rejected when its distance exceeds ``max(cutoff, 2 * current RMSD)``.
    Returns ``(R, t, keep_mask)``.
    """
    n = len(P)
    keep = np.ones(n, bool)
    R, t = kabsch(P, Q)
    for _ in range(max(1, cycles)):
        d = np.linalg.norm(P @ R + t - Q, axis=1)
        cur = float(np.sqrt((d[keep] ** 2).mean()))
        thr = max(cutoff, 2.0 * cur)
        new_keep = d <= thr
        if new_keep.sum() < min_pairs or np.array_equal(new_keep, keep):
            break
        keep = new_keep
        R, t = kabsch(P[keep], Q[keep])
    return R, t, keep


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------
@dataclass
class StructAlignResult:
    atoms_b: list                       # copy of structure B moved onto A
    rmsd: float                         # over inlier pairs
    n_pairs: int                        # inlier pairs
    rmsd_all: float                     # over all aligned pairs
    n_all: int
    tm_score: float                     # normalised by length of chain A (selection)
    chain_a: str
    chain_b: str
    rotation: np.ndarray
    translation: np.ndarray
    seq_identity: float
    refined: bool
    pairs: list = field(default_factory=list)   # per-residue records

    def summary(self):
        return (f"RMSD {self.rmsd:.3f} A over {self.n_pairs} pairs "
                f"(all {self.n_all}: {self.rmsd_all:.3f} A), TM-score {self.tm_score:.3f}, "
                f"chains {self.chain_a}/{self.chain_b}")


# ---------------------------------------------------------------------------
# Residue extraction
# ---------------------------------------------------------------------------
def _backbone_chains(atoms, allowed=None):
    """chain -> dict(kind, letters, reps) using CA (protein) / C4' (nucleic).

    ``allowed``: optional set of atom indices; a residue is kept only if its
    representative atom is in the set.  Only the first model present is used.
    """
    first_model = atoms[0].get('model', 1) if atoms else 1
    chains = {}
    seen = set()
    for idx, a in enumerate(atoms):
        if a.get('model', 1) != first_model or a['category'] != 'polymer':
            continue
        is_nuc = a.get('is_nucleic', False)
        rep = (a['name'] == "C4'") if is_nuc else a.get('is_ca', False)
        if not rep:
            continue
        key = (a['chain'], a['resi'], a.get('icode', ''))
        if key in seen:
            continue
        seen.add(key)
        if allowed is not None and idx not in allowed:
            continue
        ch = chains.setdefault(a['chain'], {'kind': 'nucleic' if is_nuc else 'protein',
                                            'letters': [], 'reps': []})
        table = NUC3TO1 if is_nuc else AA3TO1
        ch['letters'].append(table.get(a['res_name'], 'N' if is_nuc else 'X'))
        ch['reps'].append(a)
    for ch in chains.values():
        ch['seq'] = ''.join(ch['letters'])
        ch['xyz'] = np.array([[r['x'], r['y'], r['z']] for r in ch['reps']], float)
    return chains


def _pairs_from_ops(ops):
    i = j = 0
    pairs = []
    for op in ops:
        if op == 'M':
            pairs.append((i, j))
            i += 1
            j += 1
        elif op == 'X':
            i += 1
        else:
            j += 1
    return pairs


def _structure_dp(xyzA, xyzB, R, t, length_a):
    """TM-align style DP: align residues by distance after applying (R, t) to B."""
    d0 = tm_d0(length_a)
    moved = xyzB @ R + t
    diff = xyzA[:, None, :] - moved[None, :, :]
    dist2 = (diff ** 2).sum(axis=2)
    score = 1.0 / (1.0 + dist2 / (d0 * d0))
    srows = score.tolist()
    _, ops, _, _ = _gotoh(len(xyzA), len(xyzB), srows, 0.6, 0.0, False)
    return _pairs_from_ops(ops)


# ---------------------------------------------------------------------------
# Aligner
# ---------------------------------------------------------------------------
class StructuralAligner:
    @staticmethod
    def _evaluate_pair(chA, chB, pairs, cycles, cutoff):
        idx_a = np.array([p[0] for p in pairs])
        idx_b = np.array([p[1] for p in pairs])
        P, Q = chB['xyz'][idx_b], chA['xyz'][idx_a]
        R, t, keep = fit_with_rejection(P, Q, cycles=cycles, cutoff=cutoff)
        d = np.linalg.norm(P @ R + t - Q, axis=1)
        tm = tm_score(d, len(chA['xyz']))
        return R, t, keep, d, tm

    @staticmethod
    def align_detailed(atoms_a, atoms_b, chain_a=None, chain_b=None,
                       sel_a=None, sel_b=None, cycles=5, cutoff=2.0, refine=True):
        """Superpose ``atoms_b`` onto ``atoms_a``.

        ``chain_a`` / ``chain_b`` restrict the chains considered (``None`` = try all).
        ``sel_a`` / ``sel_b`` are optional sets of atom indices (from the selection
        engine) restricting which residues take part in the fit.  The returned
        ``atoms_b`` always contains *all* atoms of B, transformed.
        """
        chains_a = _backbone_chains(atoms_a, sel_a)
        chains_b = _backbone_chains(atoms_b, sel_b)
        if chain_a is not None:
            chains_a = {k: v for k, v in chains_a.items() if k == chain_a}
        if chain_b is not None:
            chains_b = {k: v for k, v in chains_b.items() if k == chain_b}
        if not chains_a or not chains_b:
            raise ValueError("Alignment failed. Missing polymer backbone atoms (CA / C4').")

        aln_cache = {}
        best = None
        for ka, cha in chains_a.items():
            for kb, chb in chains_b.items():
                if cha['kind'] != chb['kind'] or len(cha['seq']) < 3 or len(chb['seq']) < 3:
                    continue
                key = (cha['seq'], chb['seq'], cha['kind'])
                if key not in aln_cache:
                    stype = 'dna' if cha['kind'] == 'nucleic' else 'protein'
                    r = SequenceAligner.align_detailed(cha['seq'], chb['seq'], 'global', seq_type=stype)
                    # recover residue index pairs from the gapped strings
                    i = j = 0
                    pairs = []
                    for x, y in zip(r.aligned1, r.aligned2):
                        if x != '-' and y != '-':
                            pairs.append((i, j))
                        if x != '-':
                            i += 1
                        if y != '-':
                            j += 1
                    aln_cache[key] = (pairs, r.identity)
                pairs, ident = aln_cache[key]
                if len(pairs) < 3:
                    continue
                R, t, keep, d, tm = StructuralAligner._evaluate_pair(cha, chb, pairs, cycles, cutoff)
                refined = False
                if refine:
                    cur_pairs, cur = pairs, (R, t, keep, d, tm)
                    for _ in range(3):
                        new_pairs = _structure_dp(cha['xyz'], chb['xyz'], cur[0], cur[1], len(cha['xyz']))
                        if len(new_pairs) < 3 or new_pairs == cur_pairs:
                            break
                        cand = StructuralAligner._evaluate_pair(cha, chb, new_pairs, cycles, cutoff)
                        if cand[4] > cur[4] + 1e-6:
                            cur_pairs, cur = new_pairs, cand
                            refined = True
                        else:
                            break
                    pairs, (R, t, keep, d, tm) = cur_pairs, cur
                if best is None or tm > best['tm']:
                    best = dict(tm=tm, ka=ka, kb=kb, cha=cha, chb=chb, pairs=pairs, R=R, t=t,
                                keep=keep, d=d, ident=ident, refined=refined)

        if best is None:
            raise ValueError("Alignment failed. Not enough aligned residues (need at least 3 "
                             "of the same molecule type).")

        R, t, keep, d = best['R'], best['t'], best['keep'], best['d']
        rmsd_in = float(np.sqrt((d[keep] ** 2).mean()))
        rmsd_all = float(np.sqrt((d ** 2).mean()))

        moved = []
        coords = np.array([[a['x'], a['y'], a['z']] for a in atoms_b], float) @ R + t
        for a, c in zip(atoms_b, coords):
            na = a.copy()
            na['x'], na['y'], na['z'] = float(c[0]), float(c[1]), float(c[2])
            moved.append(na)

        records = []
        for (i, j), dist, inl in zip(best['pairs'], d, keep):
            ra, rb = best['cha']['reps'][i], best['chb']['reps'][j]
            records.append({'chain_a': ra['chain'], 'resi_a': ra['resi'], 'res_a': ra['res_name'],
                            'chain_b': rb['chain'], 'resi_b': rb['resi'], 'res_b': rb['res_name'],
                            'distance': float(dist), 'inlier': bool(inl)})
        return StructAlignResult(
            atoms_b=moved, rmsd=rmsd_in, n_pairs=int(keep.sum()), rmsd_all=rmsd_all,
            n_all=len(d), tm_score=best['tm'], chain_a=best['ka'], chain_b=best['kb'],
            rotation=R, translation=t, seq_identity=best['ident'], refined=best['refined'],
            pairs=records,
        )

    @staticmethod
    def align(atoms_A, atoms_B, code_A=None, code_B=None, return_tm_score=False):
        """Backwards compatible API -> ``(aligned_atoms_B, rmsd, n_pairs)`` or with tm_score."""
        r = StructuralAligner.align_detailed(atoms_A, atoms_B)
        if return_tm_score:
            return r.atoms_b, r.rmsd, r.n_pairs, r.tm_score
        return r.atoms_b, r.rmsd, r.n_pairs


def write_alignment_table(result):
    """Tab separated per-residue distance table (for export)."""
    lines = ["chain_a\tresi_a\tres_a\tchain_b\tresi_b\tres_b\tdistance_A\tinlier"]
    for p in result.pairs:
        lines.append(f"{p['chain_a']}\t{p['resi_a']}\t{p['res_a']}\t{p['chain_b']}\t{p['resi_b']}\t"
                     f"{p['res_b']}\t{p['distance']:.3f}\t{int(p['inlier'])}")
    return "\n".join(lines) + "\n"
