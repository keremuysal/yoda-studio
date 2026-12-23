"""Unit and integration tests for SMILES parsing, 3D conformer generation, and geometry optimization."""
import ast
import sys
from pathlib import Path
import numpy as np
import pytest
from PySide6.QtWidgets import QApplication

from yoda_core.smiles_builder import (
    SMILESParseError,
    SMILES_TEMPLATES,
    add_hydrogens,
    build_ligand_from_smiles,
    find_small_rings,
    generate_initial_coordinates,
    optimize_geometry,
    parse_smiles,
)


@pytest.fixture(scope="session")
def qapp():
    inst = QApplication.instance()
    if inst is None:
        inst = QApplication(sys.argv)
    return inst


def test_smiles_builder_has_zero_qt_imports():
    """Verify yoda_core/smiles_builder.py has zero dependencies on PySide6 or PyQt."""
    module_path = Path(__file__).resolve().parent.parent / "yoda_core" / "smiles_builder.py"
    with open(module_path, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read(), filename=str(module_path))

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert not alias.name.startswith(("PySide", "PyQt")), f"Illegal Qt import: {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                assert not node.module.startswith(("PySide", "PyQt")), f"Illegal Qt import from: {node.module}"


def test_simple_alkane_butane():
    """1. Basit Alkan Testi: CCCC (Bütan) için 4 C, 10 H ve C-C bağ boyunun 1.54 +- 0.05 A olduğunu doğrula."""
    atoms = build_ligand_from_smiles("CCCC")
    carbons = [a for a in atoms if a['elem'] == 'C']
    hydrogens = [a for a in atoms if a['elem'] == 'H']

    assert len(carbons) == 4, f"Expected 4 carbons in butane, got {len(carbons)}"
    assert len(hydrogens) == 10, f"Expected 10 hydrogens in butane, got {len(hydrogens)}"
    assert len(atoms) == 14

    # Verify C-C bond lengths along the chain
    c_coords = np.array([[c['x'], c['y'], c['z']] for c in carbons])
    for i in range(3):
        dist = float(np.linalg.norm(c_coords[i + 1] - c_coords[i]))
        assert 1.54 - 0.05 <= dist <= 1.54 + 0.05, f"C{i}-C{i+1} distance {dist:.4f} Å out of range 1.54 +- 0.05 Å"


def test_aromatic_ring_benzene():
    """2. Aromatik Halka Testi: c1ccccc1 (Benzen) için 6 C düzlemsel (z ~= 0) ve C-C-C açılarının 120 +- 2 deg olduğunu test et."""
    atoms = build_ligand_from_smiles("c1ccccc1")
    carbons = [a for a in atoms if a['elem'] == 'C']
    hydrogens = [a for a in atoms if a['elem'] == 'H']

    assert len(carbons) == 6, f"Expected 6 carbons in benzene, got {len(carbons)}"
    assert len(hydrogens) == 6, f"Expected 6 hydrogens in benzene, got {len(hydrogens)}"
    assert len(atoms) == 12

    # Verify planarity: z coordinates approximately 0
    max_abs_z = max(abs(c['z']) for c in carbons)
    assert max_abs_z < 0.01, f"Benzene ring not planar in z: max |z| = {max_abs_z}"

    # Verify all C-C-C bond angles are 120 +- 2 degrees
    c_coords = np.array([[c['x'], c['y'], c['z']] for c in carbons])
    for i in range(6):
        u = c_coords[(i - 1) % 6] - c_coords[i]
        v = c_coords[(i + 1) % 6] - c_coords[i]
        cos_th = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
        angle_deg = float(np.degrees(np.arccos(np.clip(cos_th, -1.0, 1.0))))
        assert 120.0 - 2.0 <= angle_deg <= 120.0 + 2.0, f"Benzene angle {angle_deg:.2f}° out of range 120 +- 2°"

    # Verify C-C bond lengths in benzene are aromatic (~1.40 A)
    for i in range(6):
        dist = float(np.linalg.norm(c_coords[(i + 1) % 6] - c_coords[i]))
        assert 1.40 - 0.05 <= dist <= 1.40 + 0.05, f"Benzene C-C bond length {dist:.4f} Å not near 1.40 Å"


def test_force_field_clash_resolution():
    """3. Kuvvet Alanı İyileşme Testi: Optimizasyon öncesi çakışık atomların optimizasyon sonrası van der Waals sınırlarının dışına çıktığını doğrula."""
    graph = parse_smiles("CCCC")
    add_hydrogens(graph)
    coords = generate_initial_coordinates(graph)

    # Intentionally introduce a severe steric clash between non-bonded atoms C0 and C3 (index 0 and 3)
    coords[3] = coords[0] + np.array([0.5, 0.0, 0.0])
    dist_before = float(np.linalg.norm(coords[0] - coords[3]))
    assert dist_before < 1.0, f"Initial distance {dist_before} should be severe clash"

    # Run energy minimization
    coords_opt = optimize_geometry(coords, graph)
    dist_after = float(np.linalg.norm(coords_opt[0] - coords_opt[3]))

    # Must move outside van der Waals clash limit (> 2.5 A)
    assert dist_after > 2.5, f"Clash not resolved! Final distance {dist_after:.3f} Å <= 2.5 Å"
    assert dist_after > dist_before + 1.5


@pytest.mark.parametrize("name,smiles,exp_min_atoms", [
    ("Aspirin", SMILES_TEMPLATES["Aspirin"], 21),
    ("Kafein", SMILES_TEMPLATES["Kafein"], 24),
    ("Parasetamol", SMILES_TEMPLATES["Parasetamol"], 20),
    ("İbuprofen", SMILES_TEMPLATES["İbuprofen"], 33),
    ("ATP", SMILES_TEMPLATES["ATP"], 47),
])
def test_predefined_molecule_templates(name, smiles, exp_min_atoms):
    """Verify that all predefined templates generate complete 3D molecules with valid coordinates."""
    atoms = build_ligand_from_smiles(smiles, res_name="LIG")
    assert len(atoms) >= exp_min_atoms, f"Template {name} produced {len(atoms)} atoms, expected >= {exp_min_atoms}"

    coords = np.array([[a['x'], a['y'], a['z']] for a in atoms])
    assert not np.isnan(coords).any(), f"NaN coordinate detected in {name}"
    assert not np.isinf(coords).any(), f"Inf coordinate detected in {name}"

    # Verify standard Yoda Studio atom dictionary structure
    for idx, a in enumerate(atoms):
        assert a['category'] == 'organic'
        assert a['res_name'] == 'LIG'
        assert a['is_het'] is True
        assert a['serial'] == idx + 1
        assert a['chain'] == 'L'
        assert a['elem'] in ('C', 'N', 'O', 'P', 'S', 'H', 'F', 'CL', 'BR', 'I')


def test_ligand_centering_and_placement():
    """Verify that specifying target center places the ligand centroid at that target."""
    target_center = np.array([25.0, -10.5, 42.0])
    atoms = build_ligand_from_smiles("CC(=O)O", center=target_center)
    coords = np.array([[a['x'], a['y'], a['z']] for a in atoms])
    calculated_centroid = np.mean(coords, axis=0)
    assert np.allclose(calculated_centroid, target_center, atol=1e-4)


def test_invalid_smiles_error_handling():
    """Verify that malformed SMILES strings raise SMILESParseError with informative messages."""
    invalid_cases = [
        "",
        "   ",
        "C((C",
        "c1ccccc",
        "C1CC",
        "C%99",
        "$$$invalid",
    ]
    for bad_smi in invalid_cases:
        with pytest.raises(SMILESParseError):
            build_ligand_from_smiles(bad_smi)


def test_ring_detection_and_heterocycles():
    """Verify cycle detection on fused and heterocyclic rings (naphthalene, pyrrole)."""
    # Naphthalene: fused 6-6
    naph_graph = parse_smiles("c1cccc2ccccc12")
    rings = find_small_rings(naph_graph)
    assert len(rings) == 2, f"Expected 2 rings in naphthalene, got {len(rings)}"
    assert all(len(r) == 6 for r in rings)

    # Pyrrole: 5-membered ring with explicit [nH]
    pyrrole_atoms = build_ligand_from_smiles("c1cc[nH]c1")
    pyr_c = [a for a in pyrrole_atoms if a['elem'] == 'C']
    pyr_n = [a for a in pyrrole_atoms if a['elem'] == 'N']
    pyr_h = [a for a in pyrrole_atoms if a['elem'] == 'H']
    assert len(pyr_c) == 4
    assert len(pyr_n) == 1
    assert len(pyr_h) == 5  # C4H5N


def test_smiles_gui_integration_and_dialog(qapp, monkeypatch):
    """Verify GUI integration: menu action, dialog UI, template selection, and 3D scene placement."""
    from PySide6.QtWidgets import QMessageBox
    import app

    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer

    try:
        # Check that 'menu_add_smiles' action exists in File menu
        file_actions = v.menu_file.actions()
        assert hasattr(v, 'act_smiles')
        assert v.act_smiles in file_actions
        assert "SMILES" in v.act_smiles.text()

        # Test SmilesInputDialog template selection and generation
        dlg = app.SmilesInputDialog(v, lang='tr', has_protein=False)
        assert dlg.combo_template.count() >= 6

        # Switch to Aspirin template
        idx_asp = 1  # Aspirin
        dlg.combo_template.setCurrentIndex(idx_asp)
        assert "CC(=O)Oc1ccccc1C(=O)O" in dlg.txt_smiles.text()
        assert dlg.txt_name.text() == "ASP"

        # Mock QMessageBox to prevent blocking modals during unit tests
        monkeypatch.setattr(QMessageBox, "information", lambda *args, **kwargs: QMessageBox.Ok)
        monkeypatch.setattr(QMessageBox, "warning", lambda *args, **kwargs: QMessageBox.Ok)

        dlg.generate_molecule()
        assert len(dlg.generated_atoms) >= 21

        # Test adding ligand to empty viewer
        v.add_smiles_ligand(dlg.generated_atoms, label="ASP")
        assert len(v.atoms) >= 21
        assert "Ligand (ASP)" in v.last_load_info["label"]
        assert len(v.bonds) > 0

        # Now test adding a second ligand (e.g. Caffeine) near existing structure
        dlg2 = app.SmilesInputDialog(v, lang='tr', has_protein=True)
        dlg2.combo_template.setCurrentIndex(2)  # Kafein
        assert "CN1C=NC2=C1C(=O)N(C(=O)N2C)C" in dlg2.txt_smiles.text()
        dlg2.generate_molecule()
        assert len(dlg2.generated_atoms) >= 24

        v.add_smiles_ligand(dlg2.generated_atoms, label="CAF")
        assert len(v.atoms) >= 45
        assert "CAF" in v.last_load_info["label"]

        # Ensure different chain letters were assigned
        chains = {a['chain'] for a in v.atoms}
        assert len(chains) >= 2
    finally:
        v.close()
        hw.close()


@pytest.mark.parametrize("smiles,min_atoms", [
    ("[Na+].[Cl-]", 2),
    ("CC(=O)[O-].[Na+]", 8),
    ("c1ccccc1.[Cl-]", 13),
    ("CC(=O)O.O", 11),
])
def test_disconnected_salt_smiles_no_linalg_error(smiles, min_atoms):
    """Regression (QW-1): Disconnected '.' SMILES (salts/counterions) must not raise LinAlgError or produce NaN/Inf."""
    graph = parse_smiles(smiles)
    add_hydrogens(graph)
    init_coords = generate_initial_coordinates(graph)
    assert init_coords.shape == (graph.num_atoms, 3)
    assert np.all(np.isfinite(init_coords))

    atoms = build_ligand_from_smiles(smiles)
    assert len(atoms) >= min_atoms
    coords = np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)
    assert np.all(np.isfinite(coords))

    # Disconnected ions/fragments must not collapse onto the exact same point
    if len(atoms) == 2:
        assert float(np.linalg.norm(coords[0] - coords[1])) >= 2.0
