import ast
import os
import sys
import numpy as np
import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication

from yoda_core.docking_io import (
    AUTODOCK_TYPE_TO_ELEMENT,
    DockingPose,
    PDBQTParser,
    affinity_to_rgb,
    analyze_pose_contacts,
    autodock_type_to_element,
    build_bond_matrix,
    build_pose_stick_mesh,
    compute_pose_colors,
    find_pose_bonds,
    parse_pdbqt,
    parse_pdbqt_file,
    parse_pdbqt_text,
)
from yoda_core.electrostatics import assign_charges


SAMPLE_MULTI_MODEL_PDBQT = """\
MODEL 1
REMARK VINA RESULT:      -9.2      0.000      0.000
REMARK  Name = inhibitor_pose_1
ROOT
ATOM      1  C1  LIG A   1      10.000  10.000  10.000  1.00  0.00     0.125 A
ATOM      2  C2  LIG A   1      11.390  10.000  10.000  1.00  0.00    -0.045 A
ATOM      3  O1  LIG A   1      12.100  11.150  10.000  1.00  0.00    -0.510 OA
ATOM      4  H1  LIG A   1      13.050  11.050  10.000  1.00  0.00     0.430 HD
ENDROOT
BRANCH   2   5
ATOM      5  C3  LIG A   1      12.100   8.650  10.000  1.00  0.00     0.210 C
ATOM      6  N1  LIG A   1      13.450   8.600  10.000  1.00  0.00    -0.380 NA
ATOM      7  S1  LIG A   1      11.300   7.100  10.000  1.00  0.00    -0.120 SA
ENDBRANCH   2   5
TORSDOF 1
ENDMDL
MODEL 2
REMARK VINA RESULT:      -8.7      1.245      2.110
ROOT
ATOM      1  C1  LIG A   1      10.500  10.200  10.100  1.00  0.00     0.125 A
ATOM      2  C2  LIG A   1      11.890  10.200  10.100  1.00  0.00    -0.045 A
ATOM      3  O1  LIG A   1      12.600  11.350  10.100  1.00  0.00    -0.510 OA
ATOM      4  H1  LIG A   1      13.550  11.250  10.100  1.00  0.00     0.430 HD
ENDROOT
BRANCH   2   5
ATOM      5  C3  LIG A   1      12.600   8.850  10.100  1.00  0.00     0.210 C
ATOM      6  N1  LIG A   1      13.950   8.800  10.100  1.00  0.00    -0.380 NA
ATOM      7  S1  LIG A   1      11.800   7.300  10.100  1.00  0.00    -0.120 SA
ENDBRANCH   2   5
TORSDOF 1
ENDMDL
MODEL 3
REMARK VINA RESULT:      -7.4      2.530      3.890
ROOT
ATOM      1  C1  LIG A   1      14.000  14.000  14.000  1.00  0.00     0.125 A
ATOM      2  C2  LIG A   1      15.390  14.000  14.000  1.00  0.00    -0.045 A
ATOM      3  O1  LIG A   1      16.100  15.150  14.000  1.00  0.00    -0.510 OA
ATOM      4  H1  LIG A   1      17.050  15.050  14.000  1.00  0.00     0.430 HD
ENDROOT
BRANCH   2   5
ATOM      5  C3  LIG A   1      16.100  12.650  14.000  1.00  0.00     0.210 C
ATOM      6  N1  LIG A   1      17.450  12.600  14.000  1.00  0.00    -0.380 NA
ATOM      7  S1  LIG A   1      15.300  11.100  14.000  1.00  0.00    -0.120 SA
ENDBRANCH   2   5
TORSDOF 1
ENDMDL
"""

SAMPLE_RECEPTOR_PDB = """\
ATOM      1  N   ALA A  10       9.500  12.500  10.000  1.00 20.00           N
ATOM      2  CA  ALA A  10      10.600  13.400  10.000  1.00 20.00           C
ATOM      3  C   ALA A  10      11.900  12.700  10.000  1.00 20.00           C
ATOM      4  O   ALA A  10      12.100  13.850  10.000  1.00 20.00           O
ATOM      5  N   SER A  11      13.800   6.000  10.000  1.00 22.00           N
ATOM      6  CA  SER A  11      14.900   6.900  10.000  1.00 22.00           C
ATOM      7  CB  SER A  11      14.500   8.300  10.000  1.00 22.00           C
ATOM      8  OG  SER A  11      13.600  11.450  10.000  1.00 22.00           O
ATOM      9  C   SER A  11      16.100   6.500  10.000  1.00 22.00           C
ATOM     10  O   SER A  11      17.100   7.200  10.000  1.00 22.00           O
ATOM     11  N   GLY A  50      45.000  45.000  45.000  1.00 18.00           N
ATOM     12  CA  GLY A  50      46.200  45.500  45.000  1.00 18.00           C
ATOM     13  C   GLY A  50      47.300  44.600  45.000  1.00 18.00           C
ATOM     14  O   GLY A  50      48.400  45.000  45.000  1.00 18.00           O
END
"""


def test_docking_io_has_zero_qt_imports():
    """Ensure yoda_core/docking_io.py contains zero Qt imports."""
    mod_path = os.path.join(
        os.path.dirname(os.path.dirname(__file__)), "yoda_core", "docking_io.py"
    )
    with open(mod_path, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read(), filename=mod_path)

    forbidden = {"pyqt5", "pyqt6", "pyside2", "pyside6", "pyvistaqt", "qtpy"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0].lower()
                assert root not in forbidden
        elif isinstance(node, ast.ImportFrom) and node.module:
            root = node.module.split(".")[0].lower()
            assert root not in forbidden


def test_multi_model_pdbqt_parsing_and_vina_affinities(tmp_path):
    """Test 1: Multi-model Vina PDBQT parsing extracts pose count, affinities, RMSDs, and atom counts."""
    poses = parse_pdbqt_text(SAMPLE_MULTI_MODEL_PDBQT)
    assert len(poses) == 3

    assert isinstance(poses[0], DockingPose)
    assert poses[0].model_index == 1
    assert poses[0].affinity == pytest.approx(-9.2)
    assert poses[0].rmsd_lb == pytest.approx(0.0)
    assert poses[0].rmsd_ub == pytest.approx(0.0)
    assert len(poses[0].atoms) == 7

    assert poses[1].model_index == 2
    assert poses[1].affinity == pytest.approx(-8.7)
    assert poses[1].rmsd_lb == pytest.approx(1.245)
    assert poses[1].rmsd_ub == pytest.approx(2.110)
    assert len(poses[1].atoms) == 7

    assert poses[2].model_index == 3
    assert poses[2].affinity == pytest.approx(-7.4)
    assert poses[2].rmsd_lb == pytest.approx(2.530)
    assert poses[2].rmsd_ub == pytest.approx(3.890)
    assert len(poses[2].atoms) == 7

    # Also test file-based entry points
    pdbqt_file = tmp_path / "vina_out.pdbqt"
    pdbqt_file.write_text(SAMPLE_MULTI_MODEL_PDBQT, encoding="utf-8")
    file_poses = parse_pdbqt_file(str(pdbqt_file))
    assert len(file_poses) == 3
    assert [p.affinity for p in file_poses] == pytest.approx([-9.2, -8.7, -7.4])
    assert len(parse_pdbqt(str(pdbqt_file))) == 3
    assert len(PDBQTParser.parse_text(SAMPLE_MULTI_MODEL_PDBQT)) == 3


def test_partial_charge_and_autodock_atom_type_parsing():
    """Test 2: Verify 'partial_charge' (float) and 'autodock_type' ('A', 'C', 'HD', 'OA', 'NA', 'SA') extraction."""
    poses = parse_pdbqt_text(SAMPLE_MULTI_MODEL_PDBQT)
    atoms = poses[0].atoms

    expected = [
        ("C1", 0.125, "A", "C"),
        ("C2", -0.045, "A", "C"),
        ("O1", -0.510, "OA", "O"),
        ("H1", 0.430, "HD", "H"),
        ("C3", 0.210, "C", "C"),
        ("N1", -0.380, "NA", "N"),
        ("S1", -0.120, "SA", "S"),
    ]
    for atom, (exp_name, exp_q, exp_ad, exp_elem) in zip(atoms, expected):
        assert atom["name"] == exp_name
        assert isinstance(atom["partial_charge"], float)
        assert atom["partial_charge"] == pytest.approx(exp_q)
        assert atom["autodock_type"] == exp_ad
        assert atom["elem"] == exp_elem
        assert atom["category"] == "organic"

    # Verify electrostatics module respects PDBQT partial_charge
    charges = assign_charges(atoms)
    np.testing.assert_allclose(charges, [e[1] for e in expected], atol=1e-6)

    # Verify halogen and metal AutoDock type mappings
    assert autodock_type_to_element("Cl") == "CL"
    assert autodock_type_to_element("Br") == "BR"
    assert autodock_type_to_element("HD") == "H"
    assert autodock_type_to_element("OA") == "O"
    assert autodock_type_to_element("Zn") == "ZN"
    assert "OA" in AUTODOCK_TYPE_TO_ELEMENT


def test_missing_remark_vina_result_defaults_to_zero_affinity():
    """Test 3: Missing REMARK VINA RESULT line must not crash and must default to affinity = 0.0."""
    pdbqt_no_remark_with_model = """\
MODEL 1
ROOT
ATOM      1  C1  UNL A   1       1.000   2.000   3.000  1.00  0.00    -0.150 A
ATOM      2  O1  UNL A   1       2.350   2.000   3.000  1.00  0.00    -0.450 OA
ENDROOT
ENDMDL
"""
    poses = parse_pdbqt_text(pdbqt_no_remark_with_model)
    assert len(poses) == 1
    assert poses[0].affinity == 0.0
    assert poses[0].rmsd_lb == 0.0
    assert poses[0].rmsd_ub == 0.0
    assert len(poses[0].atoms) == 2

    # Also test single-structure PDBQT without MODEL/ENDMDL or REMARK VINA RESULT
    pdbqt_modelless = """\
REMARK  Prepared receptor/ligand without Vina header
ROOT
ATOM      1  C1  UNL A   1       0.000   0.000   0.000  1.00  0.00     0.050 C
ATOM      2  N1  UNL A   1       1.420   0.000   0.000  1.00  0.00    -0.320 N
ENDROOT
TORSDOF 0
"""
    poses_single = parse_pdbqt_text(pdbqt_modelless)
    assert len(poses_single) == 1
    assert poses_single[0].model_index == 1
    assert poses_single[0].affinity == 0.0
    assert len(poses_single[0].atoms) == 2


def test_branch_bond_perception_and_bond_matrix():
    """Test 4: Verify BRANCH/ENDBRANCH rotatable bonds + covalent bond perception and affinity color scale."""
    poses = parse_pdbqt_text(SAMPLE_MULTI_MODEL_PDBQT)
    pose = poses[0]

    # BRANCH 2 5 connects atom serial 2 (index 1) and atom serial 5 (index 4)
    assert (2, 5) in pose.branch_bonds
    assert (1, 4) in pose.bonds

    # Covalent bonds within ROOT and BRANCH should also be detected
    assert (0, 1) in pose.bonds  # C1 - C2 (1.39 A)
    assert (1, 2) in pose.bonds  # C2 - O1 (1.35 A)
    assert (2, 3) in pose.bonds  # O1 - H1 (0.96 A)
    assert (4, 5) in pose.bonds  # C3 - N1 (1.35 A)
    assert (4, 6) in pose.bonds  # C3 - S1 (1.74 A)

    mat = build_bond_matrix(pose)
    assert mat.shape == (7, 7)
    assert mat[1, 4] == 1 and mat[4, 1] == 1
    assert mat[0, 1] == 1 and mat[1, 0] == 1

    # Affinity color scale: best (-9.2) -> dark green, middle (-8.7) -> yellow-green, worst (-7.4) -> red
    colors = compute_pose_colors(poses)
    assert len(colors) == 3
    assert colors[0] == pytest.approx((0.06, 0.65, 0.31))  # Best affinity: dark green
    assert colors[2] == pytest.approx((0.92, 0.22, 0.22))  # Worst affinity: red
    assert affinity_to_rgb(-8.0, -9.0, -7.0) == pytest.approx((0.95, 0.80, 0.12))  # Exact midpoint: yellow

    # 3D stick mesh construction
    poly = build_pose_stick_mesh(pose, color_rgb=colors[0], thickness=1.0)
    assert poly is not None
    assert poly.n_points > 0
    assert "RGB" in poly.point_data


def test_gui_docking_pose_viewer_and_pocket_hbonds(qapp):
    """Test 5: Verify ViewerWindow docking table, best-pose green highlight, 3D opacity=0.8 pose rendering, and H-bond/pocket update."""
    from app import ViewerWindow

    v = ViewerWindow()
    try:
        # Load receptor protein first
        v.load_pdb_text(SAMPLE_RECEPTOR_PDB, "receptor.pdb")
        assert len(v.atoms) == 14

        # Load multi-model Vina PDBQT
        poses = v.load_pdbqt_text(SAMPLE_MULTI_MODEL_PDBQT, "ligand_out.pdbqt")
        assert len(poses) == 3
        assert v.tbl_docking.rowCount() == 3
        assert v.tbl_docking.columnCount() == 4

        # Verify table cells
        assert v.tbl_docking.item(0, 0).text() == "1"
        assert v.tbl_docking.item(0, 1).text() == "-9.20"
        assert v.tbl_docking.item(0, 2).text() == "0.000"
        assert v.tbl_docking.item(0, 3).checkState() == Qt.Checked
        assert v.tbl_docking.item(1, 3).checkState() == Qt.Unchecked

        # Best row (row 0) should be highlighted in green
        bg_hex = v.tbl_docking.item(0, 1).background().color().name().lower()
        fg_hex = v.tbl_docking.item(0, 1).foreground().color().name().lower()
        assert bg_hex == "#14532d"
        assert fg_hex == "#4ade80"

        # 3D pose actor rendered with opacity=0.8
        assert len(v.docking_pose_actors) == 1
        assert v.docking_pose_actors[0].GetProperty().GetOpacity() == pytest.approx(0.8)

        # Receptor pocket residues near pose 1 (ALA 10 and SER 11, but not distant GLY 50) selected automatically
        assert len(v.selected_indices) > 0
        selected_resis = {v.atoms[idx]["resi"] for idx in v.selected_indices}
        assert 10 in selected_resis or 11 in selected_resis
        assert 50 not in selected_resis

        # Intermolecular H-bonds between pose 1 (O1/H1) and receptor (ALA10 O / SER11 OG) detected & rendered
        assert len(v.docking_hbond_actors) == 1

        # Switch to Pose 3 (shifted to 14,14,14) -> pocket and pose actor update cleanly
        v.select_docking_pose(2, exclusive=True)
        assert v.tbl_docking.item(2, 3).checkState() == Qt.Checked
        assert v.tbl_docking.item(0, 3).checkState() == Qt.Unchecked
        assert len(v.docking_pose_actors) == 1

        # Check all poses -> all 3 poses rendered simultaneously for comparison
        v.check_all_docking_poses()
        assert len(v.docking_pose_actors) == 3

        # rebuild_scene() preserves active docking pose actors without VTK actor leaks
        v.rebuild_scene()
        assert len(v.docking_pose_actors) == 3

        # 2D Interaction Diagram works seamlessly with active .pdbqt poses
        dlg_2d = v.show_interaction_diagram()
        assert dlg_2d is not None
        assert "</svg>" in dlg_2d.svg_content
        dlg_2d.close()

        # Clear poses -> actors removed cleanly
        v.clear_docking_poses()
        assert len(v.docking_pose_actors) == 0
        assert len(v.docking_hbond_actors) == 0
        assert v.tbl_docking.rowCount() == 0
    finally:
        v.close()
