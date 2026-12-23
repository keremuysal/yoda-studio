"""Phase 4 Unit and GUI Integration Tests for Yoda Studio.
Tests cover:
1. Non-covalent interactions engine (H-bonds, salt bridges, disulfide bridges).
2. Distance & Angle ruler math (compute_distance, compute_angle, compute_dihedral).
3. PDB and mmCIF header & experimental metadata parsing.
4. Bug fixes: #34 (HETATM nucleic acids), #35 (multi-char ligand element inference),
   #36 (CIF next-line / multiline values), #37 (PyMOL aliases and wildcard/range syntax),
   #38 (load_pdb_text non-destructive parse failure).
5. ViewerWindow GUI integration: Ruler workflow, interaction rendering, metadata overview,
   and enhanced biophysical report.
"""
import sys
import numpy as np
import pytest
from PySide6.QtWidgets import QApplication

import app
from tests.helpers import atom_line, ca_pdb, helix_ca
from yoda_core.structure import (
    PDBParser,
    parse_structure_text,
    parse_mmcif_text,
    infer_element,
    compute_distance,
    compute_angle,
    compute_dihedral,
    detect_disulfide_bridges,
    detect_salt_bridges,
    detect_hydrogen_bonds,
    detect_non_covalent_interactions,
    analyze_structure,
)
from yoda_core.selection import SelectionEngine


# =========================================================================
# 1. Non-Covalent Interactions Engine Tests
# =========================================================================

def test_detect_disulfide_bridges():
    # Two CYS residues with SG atoms at 2.05 A distance (typical disulfide bond)
    atoms = [
        atom_line(1, 'N', 'CYS', 'A', 10, 0.0, 0.0, 0.0),
        atom_line(2, 'CA', 'CYS', 'A', 10, 1.45, 0.0, 0.0),
        atom_line(3, 'CB', 'CYS', 'A', 10, 2.0, 1.4, 0.0),
        atom_line(4, 'SG', 'CYS', 'A', 10, 3.8, 1.4, 0.0, elem='S'),
        # CYS 25 with SG within 2.05 A
        atom_line(5, 'SG', 'CYS', 'A', 25, 5.85, 1.4, 0.0, elem='S'),
        atom_line(6, 'CB', 'CYS', 'A', 25, 7.6, 1.4, 0.0),
        # CYS 50 with SG far away (> 5 A)
        atom_line(7, 'SG', 'CYS', 'A', 50, 15.0, 1.4, 0.0, elem='S'),
        # MET with SD atom within 2.0 A (should NOT be picked as disulfide bridge)
        atom_line(8, 'SD', 'MET', 'A', 60, 5.85, 3.4, 0.0, elem='S'),
    ]
    parsed = PDBParser.parse_text("\n".join(atoms) + "\n")
    disulfides = detect_disulfide_bridges(parsed)

    assert len(disulfides) == 1
    bridge = disulfides[0]
    assert bridge['res1'] == 10 and bridge['res2'] == 25
    assert bridge['chain1'] == 'A' and bridge['chain2'] == 'A'
    assert abs(bridge['distance'] - 2.05) < 1e-3


def test_detect_salt_bridges():
    # LYS NZ (cation) and ASP OD1 (anion) at 3.2 A distance
    # ARG NH1 (cation) and GLU OE2 (anion) at 2.8 A distance
    # Distant pair (> 4.0 A) should be excluded
    atoms = [
        # Pair 1: LYS 15 NZ - ASP 40 OD1 (dist = 3.2 A)
        atom_line(1, 'NZ', 'LYS', 'A', 15, 0.0, 0.0, 0.0, elem='N'),
        atom_line(2, 'OD1', 'ASP', 'A', 40, 3.2, 0.0, 0.0, elem='O'),
        # Pair 2: ARG 20 NH1 - GLU 30 OE2 (dist = 2.8 A)
        atom_line(3, 'NH1', 'ARG', 'B', 20, 10.0, 0.0, 0.0, elem='N'),
        atom_line(4, 'OE2', 'GLU', 'B', 30, 12.8, 0.0, 0.0, elem='O'),
        # Pair 3: LYS 50 NZ - GLU 60 OE1 (dist = 4.8 A, exceeds cutoff)
        atom_line(5, 'NZ', 'LYS', 'A', 50, 20.0, 0.0, 0.0, elem='N'),
        atom_line(6, 'OE1', 'GLU', 'A', 60, 24.8, 0.0, 0.0, elem='O'),
    ]
    parsed = PDBParser.parse_text("\n".join(atoms) + "\n")
    salts = detect_salt_bridges(parsed, cutoff=4.0)

    assert len(salts) == 2
    pairs = {(s['cation_res'], s['anion_res']) for s in salts}
    assert (15, 40) in pairs
    assert (20, 30) in pairs


def test_detect_hydrogen_bonds():
    # Backbone NH (N) to carbonyl (O) at 2.9 A distance
    # Distance < 2.2 A (unphysical clash) or > 3.5 A (too weak) should be excluded
    atoms = [
        # Good H-bond: ALA 1 N -> GLY 5 O (dist = 2.9 A)
        atom_line(1, 'N', 'ALA', 'A', 1, 0.0, 0.0, 0.0, elem='N'),
        atom_line(2, 'O', 'GLY', 'A', 5, 2.9, 0.0, 0.0, elem='O'),
        # Too close (< 2.2 A): clash
        atom_line(3, 'N', 'LEU', 'A', 8, 10.0, 0.0, 0.0, elem='N'),
        atom_line(4, 'O', 'VAL', 'A', 12, 11.5, 0.0, 0.0, elem='O'),
        # Too far (> 3.5 A)
        atom_line(5, 'N', 'SER', 'A', 20, 20.0, 0.0, 0.0, elem='N'),
        atom_line(6, 'O', 'THR', 'A', 25, 24.0, 0.0, 0.0, elem='O'),
        # Same residue N and O (should not form intramolecular intra-residue H-bond)
        atom_line(7, 'N', 'PHE', 'A', 30, 30.0, 0.0, 0.0, elem='N'),
        atom_line(8, 'O', 'PHE', 'A', 30, 32.8, 0.0, 0.0, elem='O'),
    ]
    parsed = PDBParser.parse_text("\n".join(atoms) + "\n")
    hbonds = detect_hydrogen_bonds(parsed, min_dist=2.2, max_dist=3.5)

    assert len(hbonds) == 1
    hb = hbonds[0]
    assert hb['donor_res'] == 1 and hb['acceptor_res'] == 5
    assert abs(hb['distance'] - 2.9) < 1e-3


def test_detect_non_covalent_interactions_and_analyze_structure():
    atoms = [
        # Disulfide: CYS 1 SG - CYS 2 SG (2.05 A)
        atom_line(1, 'SG', 'CYS', 'A', 1, 0.0, 0.0, 0.0, elem='S'),
        atom_line(2, 'SG', 'CYS', 'A', 2, 2.05, 0.0, 0.0, elem='S'),
        # Salt bridge: LYS 3 NZ - ASP 4 OD1 (3.0 A)
        atom_line(3, 'NZ', 'LYS', 'A', 3, 10.0, 0.0, 0.0, elem='N'),
        atom_line(4, 'OD1', 'ASP', 'A', 4, 13.0, 0.0, 0.0, elem='O'),
        # H-bond: ASN 5 ND2 - GLN 6 OE1 (2.85 A)
        atom_line(5, 'ND2', 'ASN', 'A', 5, 20.0, 0.0, 0.0, elem='N'),
        atom_line(6, 'OE1', 'GLN', 'A', 6, 22.85, 0.0, 0.0, elem='O'),
    ]
    parsed = PDBParser.parse_text("\n".join(atoms) + "\n")
    inter = detect_non_covalent_interactions(parsed)
    assert len(inter['disulfide_bridges']) == 1
    assert len(inter['salt_bridges']) == 1
    # Both ASN-GLN and LYS-ASP (N-O pair at 3.0 A) form H-bonds
    assert len(inter['hydrogen_bonds']) == 2

    analysis = analyze_structure(parsed)
    assert 'interactions' in analysis
    assert len(analysis['interactions']['disulfide_bridges']) == 1
    assert len(analysis['interactions']['salt_bridges']) == 1
    assert len(analysis['interactions']['hydrogen_bonds']) == 2


# =========================================================================
# 2. Distance, Angle & Dihedral Ruler Math Tests
# =========================================================================

def test_compute_distance():
    p1 = np.array([0.0, 0.0, 0.0])
    p2 = np.array([3.0, 4.0, 0.0])
    assert abs(compute_distance(p1, p2) - 5.0) < 1e-6

    # Identical points
    assert compute_distance(p1, p1) == 0.0

    # 3D coordinates
    p3 = np.array([1.0, 2.0, 3.0])
    p4 = np.array([4.0, 6.0, 3.0])
    assert abs(compute_distance(p3, p4) - 5.0) < 1e-6


def test_compute_angle():
    # Right angle (90 degrees) with vertex at origin
    p1 = np.array([1.0, 0.0, 0.0])
    p2 = np.array([0.0, 0.0, 0.0])
    p3 = np.array([0.0, 1.0, 0.0])
    assert abs(compute_angle(p1, p2, p3) - 90.0) < 1e-5

    # Straight line (180 degrees)
    p4 = np.array([-1.0, 0.0, 0.0])
    assert abs(compute_angle(p1, p2, p4) - 180.0) < 1e-5

    # Equilateral triangle vertex (60 degrees)
    p5 = np.array([0.5, np.sqrt(3)/2, 0.0])
    assert abs(compute_angle(p1, p2, p5) - 60.0) < 1e-4

    # Degenerate points (zero length vector)
    assert compute_angle(p2, p2, p3) == 0.0


def test_compute_dihedral():
    # Planar trans configuration (180 degrees)
    p1 = np.array([0.0, 1.0, 0.0])
    p2 = np.array([0.0, 0.0, 0.0])
    p3 = np.array([1.0, 0.0, 0.0])
    p4 = np.array([1.0, -1.0, 0.0])
    assert abs(compute_dihedral(p1, p2, p3, p4) - 180.0) < 1e-4

    # Planar cis configuration (0 degrees)
    p4_cis = np.array([1.0, 1.0, 0.0])
    assert abs(compute_dihedral(p1, p2, p3, p4_cis)) < 1e-4

    # Dihedral angle (+/- 90 degrees)
    p4_perp = np.array([1.0, 0.0, 1.0])
    assert abs(compute_dihedral(p1, p2, p3, p4_perp) - (-90.0)) < 1e-4
    p4_perp2 = np.array([1.0, 0.0, -1.0])
    assert abs(compute_dihedral(p1, p2, p3, p4_perp2) - 90.0) < 1e-4

    # Degenerate collinear points
    assert compute_dihedral(p2, p2, p3, p4) == 0.0


# =========================================================================
# 3. PDB / mmCIF Metadata Parsing Tests
# =========================================================================

def test_pdb_header_and_resolution_metadata_parsing():
    pdb_text = (
        "HEADER    TRANSFERASE/TRANSFERASE INHIBITOR       15-OCT-24   8XYZ              \n"
        "TITLE     CRYSTAL STRUCTURE OF HUMAN KINASE IN COMPLEX WITH AN INHIBITOR       \n"
        "TITLE    2 COMPOUND ABC-123                                                     \n"
        "EXPDTA    X-RAY DIFFRACTION                                                     \n"
        "REMARK   2                                                                      \n"
        "REMARK   2 RESOLUTION.    1.85 ANGSTROMS.                                       \n"
        + atom_line(1, 'CA', 'ALA', 'A', 1, 0.0, 0.0, 0.0) + "\n"
        "END\n"
    )
    atoms, report = parse_structure_text(pdb_text, filename_hint="8xyz.pdb")
    assert len(atoms) == 1
    assert report.structure_id == "8XYZ"
    assert "HUMAN KINASE" in report.title
    assert "ABC-123" in report.title
    assert report.classification == "TRANSFERASE/TRANSFERASE INHIBITOR"
    assert report.dep_date == "15-OCT-24"
    assert report.exp_method == "X-RAY DIFFRACTION"
    assert report.resolution == 1.85


def test_mmcif_header_and_metadata_parsing():
    cif_text = (
        "data_4XYZ\n"
        "#\n"
        "_entry.id 4XYZ\n"
        "_struct.title 'Cryo-EM structure of human macromolecular complex'\n"
        "_struct_keywords.pdbx_keywords 'MEMBRANE PROTEIN'\n"
        "_database_PDB_rev.date_original 2023-11-20\n"
        "_exptl.method 'ELECTRON MICROSCOPY'\n"
        "_em_3d_reconstruction.resolution 2.65\n"
        "#\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "ATOM 1 C CA . ALA A 1 1 ? 0.0 0.0 0.0 1.00 20.00 1 A\n"
    )
    atoms, report = parse_structure_text(cif_text, filename_hint="4xyz.cif")
    assert len(atoms) == 1
    assert report.structure_id == "4XYZ"
    assert "Cryo-EM structure" in report.title
    assert report.classification == "MEMBRANE PROTEIN"
    assert report.dep_date == "2023-11-20"
    assert report.exp_method == "ELECTRON MICROSCOPY"
    assert report.resolution == 2.65


# =========================================================================
# 4. Bug Hunt & Regression Verification Tests (#34 - #38)
# =========================================================================

def test_bug34_hetatm_nucleic_acids_categorized_as_polymer():
    # Bug #34: PDB files often format modified or regular DNA/RNA residues with HETATM records.
    # PDBParser._finalize must categorize them as 'polymer' and set is_nucleic=True.
    lines = [
        atom_line(1, "O5'", 'DA', 'A', 1, 0.0, 0.0, 0.0, elem='O', het=True),
        atom_line(2, "C5'", 'DA', 'A', 1, 1.0, 0.0, 0.0, elem='C', het=True),
        atom_line(3, "C4'", 'DG', 'A', 2, 2.0, 0.0, 0.0, elem='C', het=True),
        atom_line(4, "O5'", 'U', 'B', 1, 3.0, 0.0, 0.0, elem='O', het=True),
    ]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    assert len(atoms) == 4
    for a in atoms:
        assert a['category'] == 'polymer', f"Atom {a['name']} in {a['res_name']} should be polymer"
        assert a['is_nucleic'] is True


def test_bug35_multi_char_ligand_element_inference():
    # Bug #35: Multi-char atom names in HETATMs like 'CLA', 'CL01', 'BR1', 'FE2'
    # must correctly infer CL, BR, FE, etc., and not fall back to C or B.
    # While protein hydrogens (e.g. HG21 in THR) must still infer 'H', not mercury ('HG').
    assert infer_element('CLA', 'LIG', is_het=True) == 'CL'
    assert infer_element('CL01', 'LIG', is_het=True) == 'CL'
    assert infer_element('BR1', 'LIG', is_het=True) == 'BR'
    assert infer_element('FE2', 'HEM', is_het=True) == 'FE'
    assert infer_element('MN3', 'LIG', is_het=True) == 'MN'
    assert infer_element('ZN1', 'ZN', is_het=True) == 'ZN'
    assert infer_element('CU2', 'CU', is_het=True) == 'CU'
    assert infer_element('SE4', 'MSE', is_het=True) == 'SE'

    # Protein hydrogen verification
    assert infer_element('HG21', 'THR', is_het=False) == 'H'
    assert infer_element('HA', 'ALA', is_het=False) == 'H'


def test_bug36_cif_next_line_and_multiline_block_parsing():
    # Bug #36: CIF key-value pairs where value appears on the next line or in semicolon text block
    cif_text = (
        "data_TEST\n"
        "_struct.title\n"
        ";A multi-line title\n"
        "spanning several lines\n"
        "with scientific details\n"
        ";\n"
        "_exptl.method\n"
        "X-RAY DIFFRACTION\n"
        "_refine.ls_d_res_high\n"
        "1.75\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_asym_id\n"
        "ATOM 1 C CA . ALA A 1 1 ? 0.0 0.0 0.0 1.00 20.00 1 A\n"
    )
    atoms, report = parse_mmcif_text(cif_text)
    assert len(atoms) == 1
    assert "A multi-line title" in report.title
    assert "scientific details" in report.title
    assert report.exp_method == "X-RAY DIFFRACTION"
    assert report.resolution == 1.75


def test_bug37_selection_engine_pymol_aliases_and_syntax():
    atoms = [
        {'chain': 'A', 'resi': 10, 'name': 'CA', 'elem': 'C', 'category': 'polymer', 'res_name': 'ALA', 'icode': '', 'is_het': False, 'is_nucleic': False, 'x': 0, 'y': 0, 'z': 0},
        {'chain': 'A', 'resi': 20, 'name': 'HB1', 'elem': 'H', 'category': 'polymer', 'res_name': 'ALA', 'icode': '', 'is_het': False, 'is_nucleic': False, 'x': 1, 'y': 0, 'z': 0},
        {'chain': 'A', 'resi': 50, 'name': 'O', 'elem': 'O', 'category': 'solvent', 'res_name': 'HOH', 'icode': '', 'is_het': True, 'is_nucleic': False, 'x': 5, 'y': 0, 'z': 0},
        {'chain': 'A', 'resi': 60, 'name': 'C1', 'elem': 'C', 'category': 'organic', 'res_name': 'LIG', 'icode': '', 'is_het': True, 'is_nucleic': False, 'x': 8, 'y': 0, 'z': 0},
        {'chain': 'A', 'resi': 70, 'name': 'MG', 'elem': 'MG', 'category': 'inorganic', 'res_name': 'MG', 'icode': '', 'is_het': True, 'is_nucleic': False, 'x': 12, 'y': 0, 'z': 0},
    ]

    # PyMOL aliases
    assert SelectionEngine.select("water", atoms) == {2}
    assert SelectionEngine.select("waters", atoms) == {2}
    assert SelectionEngine.select("ligand", atoms) == {3}
    assert SelectionEngine.select("ligands", atoms) == {3}
    assert SelectionEngine.select("ion", atoms) == {4}
    assert SelectionEngine.select("ions", atoms) == {4}

    # Wildcard atom matching
    assert SelectionEngine.select("name H*", atoms) == {1}
    assert SelectionEngine.select("name C?", atoms) == {0, 3}
    assert SelectionEngine.select("name ?1", atoms) == {3}

    # Colon and double dot residue ranges
    assert SelectionEngine.select("resi 10:20", atoms) == {0, 1}
    assert SelectionEngine.select("resi 10..20", atoms) == {0, 1}

    # Spaced residue range
    assert SelectionEngine.select("resi 10 - 20", atoms) == {0, 1}
    assert SelectionEngine.select("resi 10- 20", atoms) == {0, 1}


# =========================================================================
# 5. ViewerWindow GUI Integration Tests (Ruler, Interactions, Report)
# =========================================================================

def test_viewer_window_ruler_and_interactions_lifecycle(qapp, monkeypatch):
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        # Load a structure with known interactions
        # CYS 1 SG - CYS 2 SG (2.05 A, disulfide)
        # LYS 3 NZ - ASP 4 OD1 (3.0 A, salt bridge)
        # ALA 5 N - GLY 6 O (2.85 A, H-bond)
        lines = [
            atom_line(1, 'SG', 'CYS', 'A', 1, 0.0, 0.0, 0.0, elem='S'),
            atom_line(2, 'SG', 'CYS', 'A', 2, 2.05, 0.0, 0.0, elem='S'),
            atom_line(3, 'NZ', 'LYS', 'A', 3, 10.0, 0.0, 0.0, elem='N'),
            atom_line(4, 'OD1', 'ASP', 'A', 4, 13.0, 0.0, 0.0, elem='O'),
            atom_line(5, 'N', 'ALA', 'A', 5, 20.0, 0.0, 0.0, elem='N'),
            atom_line(6, 'O', 'GLY', 'A', 6, 22.85, 0.0, 0.0, elem='O'),
        ]
        pdb_txt = (
            "HEADER    TRANSFERASE                             01-JAN-25   1TST              \n"
            "TITLE     TEST RESOLUTION AND INTERACTIONS COMPLEX                              \n"
            "EXPDTA    X-RAY DIFFRACTION                                                     \n"
            "REMARK   2 RESOLUTION.    1.95 ANGSTROMS.                                       \n"
            + "\n".join(lines) + "\n"
        )
        v.load_pdb_text(pdb_txt, "1TST")
        assert len(v.atoms) == 6
        assert v.last_parse_report.resolution == 1.95

        # Overview metadata label must reflect parsed experimental details
        assert "X-RAY" in v.lbl_overview_meta.text()
        assert "1.95" in v.lbl_overview_meta.text()

        # Bug #38 verification: Loading empty/invalid text must not corrupt state
        prev_atoms = list(v.atoms)
        monkeypatch.setattr(app.QMessageBox, "warning", lambda *args, **kwargs: None)
        v.load_pdb_text("HEADER INVALID\nEND\n", "BAD")
        assert v.atoms == prev_atoms, "State should remain intact when empty atoms parsed"

        # Test Distance Ruler Mode (2 atoms)
        v.combo_ruler_mode.setCurrentIndex(0)
        assert not v.lbl_ruler_atom3.isVisible()
        v.set_ruler_atoms([0, 1])
        assert len(v.ruler_selected_atoms) == 2
        assert "2.05" in v.lbl_ruler_result.text()
        assert len(v.ruler_actors) >= 1

        # Test Point Pick Simulation
        v.clear_ruler()
        assert len(v.ruler_selected_atoms) == 0
        assert v.t('lbl_ruler_empty') in v.lbl_ruler_result.text()

        # Pick near atom 0 (coords 0, 0, 0 - centroid)
        pick_pt = np.array([0.1, 0.1, 0.0]) - v.current_centroid
        v.on_scene_point_picked(pick_pt)
        assert len(v.ruler_selected_atoms) == 1
        assert v.ruler_selected_atoms[0] == 0

        # Pick near atom 1
        pick_pt2 = np.array([2.0, 0.1, 0.0]) - v.current_centroid
        v.on_scene_point_picked(pick_pt2)
        assert len(v.ruler_selected_atoms) == 2
        assert "2.05" in v.lbl_ruler_result.text()

        # Test Angle Ruler Mode (3 atoms)
        v.combo_ruler_mode.setCurrentIndex(1)
        assert v.lbl_ruler_atom3.isVisible()
        v.set_ruler_atoms([0, 1, 2])
        assert len(v.ruler_selected_atoms) == 3
        assert "Angle:" in v.lbl_ruler_result.text()
        assert "Leg 1:" in v.lbl_ruler_result.text()

        # Test Spinbox Apply
        v.spin_ruler_a1.setValue(2)
        v.spin_ruler_a2.setValue(3)
        v.spin_ruler_a3.setValue(4)
        v.apply_ruler_spins()
        assert v.ruler_selected_atoms == [2, 3, 4]

        # Test Interactions Rendering
        assert not v.chk_interactions.isChecked()
        v.chk_interactions.setChecked(True)
        assert len(v.interactions_actors) >= 1

        # Rebuilding scene preserves interactions and ruler without leaking actors
        num_actors_before = len(v.plotter.renderer.actors)
        v.rebuild_scene()
        num_actors_after = len(v.plotter.renderer.actors)
        assert num_actors_before == num_actors_after

        # Toggle interactions off
        v.chk_interactions.setChecked(False)
        assert len(v.interactions_actors) == 0

        # Test Structure Report includes metadata and interactions network
        report_html = v.build_structure_report_html()
        assert "Experimental &amp; Identification Metadata" in report_html
        assert "1TST" in report_html
        assert "1.95" in report_html
        assert "Non-Covalent Interactions Network" in report_html
        assert "Disulfide Bridges" in report_html
        assert "Salt Bridges" in report_html
        assert "Hydrogen Bonds" in report_html
    finally:
        v.go_home()
        hw.close()
