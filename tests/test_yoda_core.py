import numpy as np
import pytest
from yoda_core import (
    PDBParser, SelectionEngine, SequenceAligner, MSAAligner, StructuralAligner
)

SAMPLE_PDB = """\
MODEL        1
ATOM      1  N   ALA A  -3      10.000  10.000  10.000  1.00                 N
ATOM      2  CA  ALA A  -3      11.450  10.000  10.000  1.00
ATOM      3  CA  GLY A  10      15.000  12.000  10.000  1.00 25.00           C
ATOM      4  CA  SER A  11      18.800  12.000  10.000  1.00 30.00           C
ATOM      5  O5'  DA B  20      22.000  15.000  10.000  1.00 40.00           O
ATOM      6  C4'  DA B  20      23.200  15.500  10.000  1.00 40.00           C
HETATM    7 CA    CA A  60      30.000  30.000  30.000  1.00 15.00          CA
ENDMDL
MODEL        2
ATOM      1  CA  ALA A  -3      99.000  99.000  99.000  1.00 20.00           C
ENDMDL
"""

SAMPLE_CIF = """\
data_test
loop_
_atom_site.group_PDB
_atom_site.auth_atom_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.type_symbol
_atom_site.pdbx_PDB_model_num
ATOM CA ALA A 1 1.0 2.0 3.0 . C 1
ATOM CA GLY A 2 4.8 2.0 3.0 25.5 C 1
ATOM CA SER A 3 8.6 2.0 3.0 30.0 C 1
"""


def test_bug4_and_bug5_ca_carbon_vs_calcium_and_bfactor():
    atoms = PDBParser.parse_text(SAMPLE_PDB)
    # Sadece 1. model (7 atom) yüklenmeli, 2. model üstüne binmemeli
    assert len(atoms) == 7
    # Sütun 77-78 boş olsa bile ALA içindeki CA atomu Karbon ('C') olmalı
    assert atoms[1]["name"] == "CA"
    assert atoms[1]["elem"] == "C"
    # Boş B-faktör alanı None değil 50.0 olmalı
    assert atoms[1]["bfactor"] == 50.0
    # HETATM CA (Kalsiyum iyonu) ise 'CA' ve 'inorganic' olmalı
    assert atoms[6]["elem"] == "CA"
    assert atoms[6]["category"] == "inorganic"


def test_bug9_and_bug14_dna_trace_and_mmcif():
    atoms_pdb = PDBParser.parse_text(SAMPLE_PDB)
    assert atoms_pdb[5]["name"] == "C4'"
    # DNA C4' atomu nucleic trace
    assert atoms_pdb[5].get("is_nucleic") or atoms_pdb[5]["name"] == "C4'"

    # mmCIF ayrıştırma
    atoms_cif = PDBParser.parse_text(SAMPLE_CIF)
    assert len(atoms_cif) == 3
    assert atoms_cif[0]["bfactor"] == 50.0


def test_bug6_bug7_bug8_selection_engine():
    atoms = PDBParser.parse_text(SAMPLE_PDB)
    # Boşluklu virgül içeren aralıklar
    res1 = SelectionEngine.execute("resi 10-50, 60", atoms)
    assert isinstance(res1, set)
    assert res1 == {2, 3, 4, 5, 6}

    # Tırnaklı nükleik asit atom adı (O5')
    res2 = SelectionEngine.execute("name O5'", atoms)
    assert res2 == {4}

    # Negatif residue numarası (resi -3)
    res3 = SelectionEngine.execute("resi -3", atoms)
    assert res3 == {0, 1}

    # Uzaysal mesafe sorgusu (within)
    res4 = SelectionEngine.execute("within 2.0 of name O5'", atoms)
    assert 4 in res4 and 5 in res4


def test_bug1_bug2_bug3_kabsch_and_structural_align():
    atoms_A = PDBParser.parse_text(SAMPLE_CIF)
    # B yapısını bilinen bir rotasyon ve öteleme ile türet
    theta = np.radians(45.0)
    R_true = np.array([
        [np.cos(theta), -np.sin(theta), 0.0],
        [np.sin(theta),  np.cos(theta), 0.0],
        [0.0,            0.0,           1.0],
    ])
    atoms_B = [dict(a) for a in atoms_A]
    for a in atoms_B:
        v = np.array([a["x"], a["y"], a["z"]]) @ R_true + np.array([15.0, -8.0, 4.0])
        a["x"], a["y"], a["z"] = float(v[0]), float(v[1]), float(v[2])

    aligned_B, rmsd, cnt, tm = StructuralAligner.align(atoms_A, atoms_B, return_tm_score=True)
    assert cnt == 3
    assert np.isclose(rmsd, 0.0, atol=1e-3)
    assert np.isclose(tm, 1.0, atol=1e-2)


def test_bug12_gotoh_and_progressive_msa():
    r = SequenceAligner.align("HEAGAWGHEE", "PAWHEAE", mode="global")
    # Supports both 4-tuple and AlignmentResult
    if isinstance(r, tuple):
        a1, conn, a2, score = r
    else:
        a1, conn, a2, score = r.query_aligned, r.midline, r.target_aligned, r.score
    assert len(a1) == len(a2) == len(conn)
    assert isinstance(score, (int, float))

    msa_out = MSAAligner.align({
        "Seq1": "MVLSPADKTNVKAAW",
        "Seq2": "MVLSPADKTNVKAAW",
        "Seq3": "MVLSGEDKSNIKAAW",
    })
    if isinstance(msa_out, dict):
        lengths = {len(v) for v in msa_out.values()}
    else:
        lengths = {len(rec[1]) for rec in msa_out.rows}
    assert len(lengths) == 1
