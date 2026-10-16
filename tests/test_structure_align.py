import numpy as np
import pytest
from helpers import atom_line, ca_pdb, wavy_ca

from yoda_core.structure import PDBParser
from yoda_core.structure_align import (
    StructuralAligner, fit_with_rejection, kabsch, rmsd, tm_d0, tm_score, write_alignment_table,
)


def rot(seed=0):
    rng = np.random.default_rng(seed)
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q @ np.diag(np.sign(np.diag(r)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    return q


def moved(coords, seed=0, shift=(7.0, -3.0, 11.0)):
    return np.asarray(coords) @ rot(seed) + np.array(shift)


# --------------------------------------------------------------- Kabsch ------
def test_kabsch_recovers_rigid_transform_exactly():
    """Regression: the old code transposed R and returned 21.4 A for identical shapes."""
    rng = np.random.default_rng(0)
    A = rng.normal(size=(60, 3)) * 10
    B = moved(A, seed=3)
    R, t = kabsch(B, A)
    assert abs(np.linalg.det(R) - 1) < 1e-9
    assert rmsd(B @ R + t, A) < 1e-9


def test_kabsch_returns_proper_rotation_for_mirror_image():
    rng = np.random.default_rng(1)
    A = rng.normal(size=(30, 3)) * 5
    mirror = A * np.array([1, 1, -1])
    R, t = kabsch(mirror, A)
    assert abs(np.linalg.det(R) - 1) < 1e-9           # never a reflection
    assert rmsd(mirror @ R + t, A) > 0.5               # a mirror image cannot be superposed


def test_tm_score_properties():
    assert tm_score(np.zeros(100), 100) == pytest.approx(1.0)
    assert tm_score(np.full(100, 50.0), 100) < 0.01
    assert tm_d0(10) == 0.5 and tm_d0(300) > 5


def test_outlier_rejection_ignores_displaced_pairs():
    rng = np.random.default_rng(2)
    A = rng.normal(size=(80, 3)) * 12
    B = moved(A, seed=4)
    B[:6] += 20.0                                      # 6 gross outliers
    R, t, keep = fit_with_rejection(B, A, cycles=8)
    assert keep.sum() == 74 and not keep[:6].any()
    assert rmsd(B[keep] @ R + t, A[keep]) < 1e-6


# -------------------------------------------------------------- aligner ------
def parse(text):
    return PDBParser.parse_text(text)


def test_identical_shape_chain_aligns_with_zero_rmsd():
    ca = wavy_ca(60)
    A = parse(ca_pdb(ca))
    B = parse(ca_pdb(moved(ca)))
    r = StructuralAligner.align_detailed(A, B)
    assert r.rmsd < 1e-3 and r.n_pairs == 60 and r.tm_score > 0.99
    # returned atoms are B moved onto A
    xa = np.array([[a['x'], a['y'], a['z']] for a in A])
    xb = np.array([[a['x'], a['y'], a['z']] for a in r.atoms_b])
    assert np.abs(xa - xb).max() < 1e-2


def test_pairing_is_by_residue_not_by_character():
    """B lacks the first 5 residues: residue-level pairing still gives RMSD 0.
    (The old code aligned the concatenated 3-letter strings character by character.)"""
    ca = wavy_ca(60)
    A = parse(ca_pdb(ca))
    B = parse(ca_pdb(moved(ca)[5:], start=6, residues=None).replace('\n', '\n'))
    # keep identity of residue names for the surviving residues
    from helpers import AA_CYCLE
    names = [AA_CYCLE[k % len(AA_CYCLE)] for k in range(60)][5:]
    B = parse(ca_pdb(moved(ca)[5:], start=6, residues=names))
    r = StructuralAligner.align_detailed(A, B)
    assert r.n_all == 55 and r.rmsd < 1e-3


def test_best_chain_pair_chosen_by_tm_score_not_by_rmsd():
    ca = wavy_ca(60)
    A = parse(ca_pdb(ca, chain='A'))
    decoy = wavy_ca(60, seed=99)
    B = parse(ca_pdb(decoy, chain='X') + ca_pdb(moved(ca), chain='Y', serial0=100))
    r = StructuralAligner.align_detailed(A, B)
    assert (r.chain_a, r.chain_b) == ('A', 'Y') and r.rmsd < 1e-3


def test_chain_restriction_and_selection_restriction():
    ca = wavy_ca(60)
    A = parse(ca_pdb(ca, chain='A') + ca_pdb(wavy_ca(60, 5), chain='B', serial0=100))
    B = parse(ca_pdb(moved(ca)))
    r = StructuralAligner.align_detailed(A, B, chain_a='A')
    assert r.chain_a == 'A'
    first30 = {i for i, a in enumerate(A) if a['chain'] == 'A' and a['resi'] <= 30}
    r2 = StructuralAligner.align_detailed(A, B, sel_a=first30)
    assert r2.n_all <= 30 and r2.rmsd < 1e-3


def test_chain_filter_without_match_raises():
    A = parse(ca_pdb(wavy_ca(20)))
    B = parse(ca_pdb(wavy_ca(20)))
    with pytest.raises(ValueError):
        StructuralAligner.align_detailed(A, B, chain_a='Z')


def test_outlier_residues_reported_separately_from_inlier_rmsd():
    ca = wavy_ca(60)
    moved_ca = moved(ca)
    moved_ca[10:15] += 15.0
    A, B = parse(ca_pdb(ca)), parse(ca_pdb(moved_ca))
    r = StructuralAligner.align_detailed(A, B)
    assert r.n_pairs == 55 and r.rmsd < 0.05 and r.rmsd_all > 1.0
    assert sum(not p['inlier'] for p in r.pairs) == 5
    assert "distance_A" in write_alignment_table(r)


def test_no_hardcoded_result_for_1cll_1qx5_codes():
    ca = wavy_ca(50)
    A, B = parse(ca_pdb(ca)), parse(ca_pdb(moved(ca)))
    _, rms, cnt = StructuralAligner.align(A, B, '1CLL', '1QX5')
    assert rms != 3.81 and cnt != 57 and rms < 1e-3


def test_point_mutations_do_not_break_alignment():
    from helpers import AA_CYCLE
    ca = wavy_ca(80, seed=11)
    names = [AA_CYCLE[k % len(AA_CYCLE)] for k in range(80)]
    mutated = list(names)
    for k in range(0, 80, 4):
        mutated[k] = 'TRP' if names[k] != 'TRP' else 'ALA'
    A = parse(ca_pdb(ca, residues=names))
    B = parse(ca_pdb(moved(ca, seed=8), residues=mutated))
    r = StructuralAligner.align_detailed(A, B)
    assert r.n_all >= 70 and r.rmsd < 1e-2


def test_nucleic_acid_alignment_uses_c4_prime():
    res = ['DA', 'DC', 'DG', 'DT'] * 8
    coords = wavy_ca(len(res), seed=3)
    def nuc(cs, ser0=1):
        return "\n".join(atom_line(ser0 + i, "C4'", res[i], 'A', i + 1, *c, elem='C')
                         for i, c in enumerate(cs)) + "\n"
    A, B = parse(nuc(coords)), parse(nuc(moved(coords, seed=2)))
    r = StructuralAligner.align_detailed(A, B)
    assert r.n_all == len(res) and r.rmsd < 1e-3


def test_protein_and_nucleic_are_not_mixed():
    A = parse(ca_pdb(wavy_ca(20)))
    nuc = "\n".join(atom_line(i + 1, "C4'", 'DA', 'A', i + 1, *c, elem='C') for i, c in enumerate(wavy_ca(20))) + "\n"
    with pytest.raises(ValueError):
        StructuralAligner.align_detailed(A, parse(nuc))


def test_too_few_residues_raises_clear_error():
    A, B = parse(ca_pdb(wavy_ca(2))), parse(ca_pdb(wavy_ca(2)))
    with pytest.raises(ValueError):
        StructuralAligner.align_detailed(A, B)
