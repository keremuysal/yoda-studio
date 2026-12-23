"""Unit and GUI integration tests for the 2D Ligand Interaction Diagram (PoseView) engine."""

import math
import xml.etree.ElementTree as ET
import numpy as np
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication

from yoda_core.interaction_2d import (
    analyze_ligand_interactions,
    compute_ligand_solvent_exposure,
    detect_aromatic_rings,
    generate_interaction_svg,
    list_structure_ligands,
    project_ligand_2d,
)
from yoda_core.structure import PDBParser


def _make_tilted_benzene_atoms(bond_len: float = 1.395) -> list[dict]:
    """Construct a planar 6-membered benzene ring rotated into arbitrary 3D orientation."""
    # Regular hexagon in the XY plane with radius = bond_len
    angles = [k * math.pi / 3.0 for k in range(6)]
    pts_local = np.array(
        [[bond_len * math.cos(a), bond_len * math.sin(a), 0.0] for a in angles],
        dtype=float,
    )
    # Apply an arbitrary 3D rotation (Rx(37 deg) * Ry(53 deg) * Rz(19 deg)) + translation
    ax, ay, az = math.radians(37.0), math.radians(53.0), math.radians(19.0)
    rx = np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(ax), -math.sin(ax)],
        [0.0, math.sin(ax), math.cos(ax)],
    ])
    ry = np.array([
        [math.cos(ay), 0.0, math.sin(ay)],
        [0.0, 1.0, 0.0],
        [-math.sin(ay), 0.0, math.cos(ay)],
    ])
    rz = np.array([
        [math.cos(az), -math.sin(az), 0.0],
        [math.sin(az), math.cos(az), 0.0],
        [0.0, 0.0, 1.0],
    ])
    rot = rz @ ry @ rx
    translation = np.array([12.4, -7.8, 23.1], dtype=float)
    pts_3d = pts_local @ rot.T + translation

    atoms = []
    for i, (x, y, z) in enumerate(pts_3d):
        atoms.append({
            "is_het": True,
            "name": f"C{i + 1}",
            "res_name": "BEN",
            "chain": "A",
            "resi": 500,
            "icode": "",
            "x": float(x),
            "y": float(y),
            "z": float(z),
            "elem": "C",
            "category": "organic",
            "model": 1,
        })
    return atoms


def _make_catalytic_pocket_complex() -> list[dict]:
    """Build a synthetic protein-ligand complex containing:
    - An aromatic-polar ligand (6-membered benzene ring C1..C6 + carbonyl O1 + amine N1),
    - SER 195 forming a 2.8 A hydrogen bond with ligand O1,
    - ASP 102 forming a 3.1 A salt bridge with ligand cationic N1,
    - HIS 57 / PHE 215 forming a parallel pi-pi stack above the ligand benzene ring,
    - VAL 213 forming a 3.6 A hydrophobic contact with ligand C4,
    - Open solvent-exposed side around C5/C6.
    """
    atoms = []
    # Ligand ring in XY plane (z = 0), radius = 1.40 A
    ring_r = 1.40
    for i in range(6):
        ang = i * math.pi / 3.0
        atoms.append({
            "is_het": True,
            "name": f"C{i + 1}",
            "res_name": "LIG",
            "chain": "A",
            "resi": 900,
            "icode": "",
            "x": round(ring_r * math.cos(ang), 3),
            "y": round(ring_r * math.sin(ang), 3),
            "z": 0.0,
            "elem": "C",
            "category": "organic",
            "model": 1,
        })
    # Substituent O1 attached to C1 (at x=1.40, y=0) -> O1 at (2.65, 0.0, 0.0)
    atoms.append({
        "is_het": True,
        "name": "O1",
        "res_name": "LIG",
        "chain": "A",
        "resi": 900,
        "icode": "",
        "x": 2.65,
        "y": 0.0,
        "z": 0.0,
        "elem": "O",
        "category": "organic",
        "model": 1,
    })
    # Substituent N1 attached to C2 (at x=0.70, y=1.212) -> N1 at (1.35, 2.35, 0.0)
    atoms.append({
        "is_het": True,
        "name": "N1",
        "res_name": "LIG",
        "chain": "A",
        "resi": 900,
        "icode": "",
        "x": 1.35,
        "y": 2.35,
        "z": 0.0,
        "elem": "N",
        "category": "organic",
        "model": 1,
    })

    # 1. SER 195: OG donor at distance 2.80 A from ligand O1 (2.65 + 2.80 = 5.45, 0.0, 0.0)
    atoms.extend([
        {
            "is_het": False, "name": "CA", "res_name": "SER", "chain": "A",
            "resi": 195, "icode": "", "x": 6.80, "y": 0.20, "z": 0.0,
            "elem": "C", "category": "polymer", "model": 1,
        },
        {
            "is_het": False, "name": "OG", "res_name": "SER", "chain": "A",
            "resi": 195, "icode": "", "x": 5.45, "y": 0.0, "z": 0.0,
            "elem": "O", "category": "polymer", "model": 1,
        },
    ])

    # 2. ASP 102: OD1 anionic oxygen at distance 3.10 A from ligand N1 (1.35, 2.35 + 3.10 = 5.45, 0.0)
    atoms.extend([
        {
            "is_het": False, "name": "CA", "res_name": "ASP", "chain": "A",
            "resi": 102, "icode": "", "x": 1.50, "y": 6.80, "z": 0.0,
            "elem": "C", "category": "polymer", "model": 1,
        },
        {
            "is_het": False, "name": "OD1", "res_name": "ASP", "chain": "A",
            "resi": 102, "icode": "", "x": 1.35, "y": 5.45, "z": 0.0,
            "elem": "O", "category": "polymer", "model": 1,
        },
    ])

    # 3. PHE 215: Aromatic benzene ring stacked parallel at z = 3.80 A above ligand ring
    phe_names = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
    for k, aname in enumerate(phe_names):
        ang = k * math.pi / 3.0
        atoms.append({
            "is_het": False, "name": aname, "res_name": "PHE", "chain": "A",
            "resi": 215, "icode": "",
            "x": round(ring_r * math.cos(ang), 3),
            "y": round(ring_r * math.sin(ang) - 0.5, 3),
            "z": 3.80,
            "elem": "C", "category": "polymer", "model": 1,
        })

    # 4. VAL 213: Hydrophobic contact CG1 at 3.60 A from ligand C4 (-1.40, 0.0, 0.0) -> (-5.00, 0.0, 0.0)
    atoms.extend([
        {
            "is_het": False, "name": "CA", "res_name": "VAL", "chain": "A",
            "resi": 213, "icode": "", "x": -6.30, "y": 0.0, "z": 0.0,
            "elem": "C", "category": "polymer", "model": 1,
        },
        {
            "is_het": False, "name": "CG1", "res_name": "VAL", "chain": "A",
            "resi": 213, "icode": "", "x": -5.00, "y": 0.0, "z": 0.0,
            "elem": "C", "category": "polymer", "model": 1,
        },
    ])

    return atoms


# ---------------------------------------------------------------------------
# 1. 2B İzdüşüm Testi (Planar Benzene Ring Distance Preservation)
# ---------------------------------------------------------------------------
def test_planar_benzene_2d_projection_preserves_interatomic_distances():
    """Verify that projecting a planar benzene ring (tilted in 3D space) onto 2D
    preserves all pairwise interatomic distances (1-2 ortho, 1-3 meta, 1-4 para).
    """
    benzene_atoms = _make_tilted_benzene_atoms(bond_len=1.395)
    coords_3d = np.array([[a["x"], a["y"], a["z"]] for a in benzene_atoms], dtype=float)
    coords_2d = project_ligand_2d(benzene_atoms)

    assert coords_2d.shape == (6, 2)

    # All pairwise 2D distances must match 3D distances
    dist_3d = np.linalg.norm(coords_3d[:, None, :] - coords_3d[None, :, :], axis=-1)
    dist_2d = np.linalg.norm(coords_2d[:, None, :] - coords_2d[None, :, :], axis=-1)
    np.testing.assert_allclose(dist_2d, dist_3d, atol=1e-4)

    # Check adjacent C-C bond lengths specifically (~1.395 A)
    for i in range(6):
        j = (i + 1) % 6
        d_bond = float(np.linalg.norm(coords_2d[i] - coords_2d[j]))
        assert abs(d_bond - 1.395) < 1e-4


def test_nonplanar_ligand_force_directed_resolves_clashes():
    """Verify that a non-planar 3D conformer with vertically stacked atoms is relaxed
    by the force-directed layout so no two non-bonded atoms overlap in 2D.
    """
    # Two atoms stacked along Z (which would collapse onto the same point in pure XY projection)
    nonplanar_atoms = [
        {"x": 0.0, "y": 0.0, "z": 0.0, "elem": "C"},
        {"x": 1.5, "y": 0.0, "z": 0.0, "elem": "C"},
        {"x": 1.5, "y": 1.5, "z": 0.0, "elem": "C"},
        {"x": 0.0, "y": 1.5, "z": 0.5, "elem": "C"},
        {"x": 0.0, "y": 1.5, "z": 2.0, "elem": "O"},  # vertically above atom 3 in Z
    ]
    bonds = [(0, 1), (1, 2), (2, 3), (3, 4)]
    coords_2d = project_ligand_2d(nonplanar_atoms, bonds=bonds, optimize=True)
    assert coords_2d.shape == (5, 2)
    # Every pair of distinct atoms must be separated in 2D
    for i in range(5):
        for j in range(i + 1, 5):
            d2 = float(np.linalg.norm(coords_2d[i] - coords_2d[j]))
            assert d2 > 0.75


# ---------------------------------------------------------------------------
# 2. Etkileşim Çizgisi Testi (H-Bond Dashed Line & Distance Label)
# ---------------------------------------------------------------------------
def test_hbond_interaction_line_has_stroke_dasharray_and_distance():
    """Verify that a known donor-acceptor H-bond produces a dashed line
    (stroke-dasharray) and distance label (2.8 Å) in the generated SVG.
    """
    atoms = _make_catalytic_pocket_complex()
    analysis = analyze_ligand_interactions(atoms, cutoff=4.0)

    # Confirm H-bond with SER 195 at 2.8 A is detected
    hbonds = [it for it in analysis["interactions"] if it["type"] == "hbond"]
    assert len(hbonds) >= 1
    ser_hb = next(it for it in hbonds if it["residue_label"] == "SER 195")
    assert abs(ser_hb["distance"] - 2.8) < 0.05
    assert ser_hb["donor"] == "residue"
    assert ser_hb["acceptor"] == "ligand"

    svg_text = generate_interaction_svg(analysis)
    assert "stroke-dasharray" in svg_text
    assert 'class="interaction-hbond"' in svg_text
    assert "2.8 Å" in svg_text
    assert "SER 195" in svg_text


# ---------------------------------------------------------------------------
# 3. SVG Sözdizimi Testi (Valid W3C XML Structure & Closing </svg> Tag)
# ---------------------------------------------------------------------------
def test_svg_syntax_is_valid_xml_and_has_closing_svg_tag():
    """Verify that generated SVG output is well-formed XML and ends with </svg>."""
    atoms = _make_catalytic_pocket_complex()
    svg_text = generate_interaction_svg(atoms, cutoff=4.0)

    assert svg_text.strip().startswith("<svg")
    assert svg_text.strip().endswith("</svg>")

    # Parse with Python's standard XML parser to guarantee valid XML structure
    root = ET.fromstring(svg_text)
    assert root.tag.endswith("svg")

    # Verify required SVG primitives (<line>, <circle>, <text>, <path>) exist
    tags = {elem.tag.split("}")[-1] for elem in root.iter()}
    assert "svg" in tags
    assert "line" in tags
    assert "circle" in tags
    assert "text" in tags
    assert "path" in tags


# ---------------------------------------------------------------------------
# 4. PoseView Symbology & Radial Placement Tests
# ---------------------------------------------------------------------------
def test_poseview_symbology_salt_bridge_pi_stacking_hydrophobic_and_solvent():
    """Verify that Salt Bridges, pi-pi Stacking, Hydrophobic Sunburst Arcs,
    Solvent Exposure Halos, and Radial Residue Capsules are all accurately generated.
    """
    atoms = _make_catalytic_pocket_complex()
    analysis = analyze_ligand_interactions(atoms, cutoff=4.0)

    counts = analysis["counts"]
    assert counts["hbond"] >= 1
    assert counts["salt_bridge"] >= 1
    assert counts["pi_stacking"] >= 1
    assert counts["hydrophobic"] >= 1

    # Check solvent exposure detected on open end of ligand
    exposed = [e for e in analysis["solvent_exposure"] if e["is_solvent_exposed"]]
    assert len(exposed) >= 1

    # Check non-overlapping radial placement of pocket residues outside ligand
    res_positions = [np.array(r["pos_2d"]) for r in analysis["pocket_residues"]]
    assert len(res_positions) == 4
    for i in range(len(res_positions)):
        assert np.linalg.norm(res_positions[i]) >= 3.0
        for j in range(i + 1, len(res_positions)):
            assert np.linalg.norm(res_positions[i] - res_positions[j]) >= 1.5

    svg_text = generate_interaction_svg(analysis, dark_mode=False)
    assert 'class="interaction-salt-bridge"' in svg_text
    assert 'class="salt-charge-circle"' in svg_text
    assert 'class="interaction-pi-stacking"' in svg_text
    assert 'class="hydrophobic-arc"' in svg_text
    assert 'class="hydrophobic-spoke"' in svg_text
    assert 'class="solvent-halo"' in svg_text
    assert "ASP 102" in svg_text
    assert "PHE 215" in svg_text
    assert "VAL 213" in svg_text


# ---------------------------------------------------------------------------
# 5. GUI Dialog & 300 DPI Export Integration Test
# ---------------------------------------------------------------------------
def test_gui_ligand_diagram_dialog_and_exports(tmp_path):
    """Verify that ViewerWindow opens LigandDiagramDialog with QSvgWidget and exports
    valid SVG and 300 DPI PNG files.
    """
    app_inst = QApplication.instance() or QApplication([])
    import app as yoda_app

    atoms = _make_catalytic_pocket_complex()
    pdb_text = yoda_app.format_pdb(atoms)

    home = yoda_app.HomeWindow()
    viewer = yoda_app.ViewerWindow(home, "tr")
    viewer.load_pdb_text(pdb_text, "CatalyticComplex")

    assert viewer.btn_interaction_2d.text() == "🗺️ 2B Etkileşim Haritası"

    dlg = viewer.show_interaction_diagram()
    assert dlg is not None
    assert isinstance(dlg, yoda_app.LigandDiagramDialog)
    assert dlg.svg_widget is not None
    assert dlg.svg_content.strip().endswith("</svg>")

    # Test SVG export
    svg_path = tmp_path / "poseview_out.svg"
    saved_svg = dlg.save_svg(str(svg_path))
    assert saved_svg is not None
    assert svg_path.exists()
    ET.fromstring(svg_path.read_text(encoding="utf-8"))

    # Test 300 DPI PNG export
    png_path = tmp_path / "poseview_out_300dpi.png"
    saved_png = dlg.save_png(str(png_path), dpi=300)
    assert saved_png is not None
    assert png_path.exists()
    img = QImage(str(png_path))
    assert not img.isNull()
    assert img.width() >= 2500
    assert img.height() >= 1900
    # Verify 300 DPI metadata (~11811 dots per meter)
    assert abs(img.dotsPerMeterX() - int(round(300 / 0.0254))) <= 5

    dlg.close()
    viewer.close()
    home.close()


def test_ca_atom_not_misclassified_as_calcium():
    """Regression (QW-1): Missing/empty elem on alpha-carbon CA must resolve to 'C', not 'CA' (Calcium)."""
    from yoda_core.interaction_2d import _ensure_atom_categories

    raw_atoms = [
        {"name": "CA", "res_name": "ALA", "chain": "A", "resi": 1, "x": 0.0, "y": 0.0, "z": 0.0},
        {"name": "CA", "res_name": "SER", "chain": "A", "resi": 2, "x": 3.8, "y": 0.0, "z": 0.0, "elem": ""},
        {"name": "CA", "res_name": "MSE", "chain": "A", "resi": 3, "x": 7.6, "y": 0.0, "z": 0.0, "is_het": True},
        {"name": "CA", "res_name": "CA", "chain": "A", "resi": 401, "x": 12.0, "y": 0.0, "z": 0.0, "is_het": True},
    ]
    categorized = _ensure_atom_categories(raw_atoms)

    assert categorized[0]["elem"] == "C"
    assert categorized[0]["category"] == "polymer"
    assert categorized[1]["elem"] == "C"
    assert categorized[1]["category"] == "polymer"
    assert categorized[2]["elem"] == "C"
    assert categorized[3]["elem"] == "CA"
    assert categorized[3]["category"] == "inorganic"


def test_pca_axis_sign_consistency_between_projection_and_analysis():
    """Regression (QW-1): PCA axes returned for pocket layout must match sign flips applied by project_ligand_2d."""
    # Construct a planar asymmetric ligand whose raw SVD flips sign along at least one axis
    lig_coords_3d = np.array([
        [-3.0, -0.5, 0.0],
        [-1.5, -0.5, 0.0],
        [0.0, -0.5, 0.0],
        [1.5, -0.5, 0.0],
        [-3.0, 1.0, 0.0],
        [0.0, -2.5, 0.0],
    ], dtype=float)
    lig_atoms = [
        {
            "is_het": True, "name": f"C{i + 1}", "res_name": "LIG", "chain": "A", "resi": 900,
            "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
            "elem": "C", "category": "organic", "model": 1,
        }
        for i, p in enumerate(lig_coords_3d)
    ]

    coords_2d, pca_axes = project_ligand_2d(lig_atoms, optimize=False, return_axes=True)
    centered_3d = lig_coords_3d - lig_coords_3d.mean(axis=0, keepdims=True)
    np.testing.assert_allclose(centered_3d @ pca_axes, coords_2d, atol=1e-10)

    # Also verify pocket residue on one side of a tilted benzene stays on that same side in 2D
    atoms = _make_tilted_benzene_atoms(bond_len=1.395)
    c1 = np.array([atoms[0]["x"], atoms[0]["y"], atoms[0]["z"]])
    centroid = np.mean([[a["x"], a["y"], a["z"]] for a in atoms], axis=0)
    outward_3d = c1 - centroid
    outward_3d = outward_3d / np.linalg.norm(outward_3d)
    prot_pt = c1 + 3.2 * outward_3d
    atoms.append({
        "is_het": False, "name": "CG1", "res_name": "VAL", "chain": "A", "resi": 10,
        "x": float(prot_pt[0]), "y": float(prot_pt[1]), "z": float(prot_pt[2]),
        "elem": "C", "category": "polymer", "model": 1,
    })

    analysis = analyze_ligand_interactions(atoms, cutoff=4.0)
    assert len(analysis["pocket_residues"]) == 1
    res_pos_2d = np.array(analysis["pocket_residues"][0]["pos_2d"])
    c1_2d = analysis["ligand_coords_2d"][0]
    lig_center_2d = analysis["ligand_coords_2d"].mean(axis=0)
    assert float(np.dot(res_pos_2d - lig_center_2d, c1_2d - lig_center_2d)) > 0.0


def test_interaction_cutoff_respects_min_bounds():
    """Regression (QW-1): Salt bridge (<= min(cutoff, 4.0)), H-bond (<= min(cutoff, 3.5)), and pi-stacking respect tight and wide cutoffs."""
    atoms = _make_catalytic_pocket_complex()

    # Tight cutoff (2.5 A): 2.8 A H-bond, 3.1 A salt bridge, and 3.8 A pi-stacking must NOT be detected
    tight = analyze_ligand_interactions(atoms, cutoff=2.5)
    assert tight["counts"]["hbond"] == 0
    assert tight["counts"]["salt_bridge"] == 0
    assert tight["counts"]["pi_stacking"] == 0

    # Wide cutoff (6.0 A): contacts beyond physical limits (4.0 A salt bridge, 3.5 A H-bond) must still be excluded
    far_atoms = [
        {"is_het": True, "name": "N1", "res_name": "LIG", "chain": "A", "resi": 900,
         "x": 0.0, "y": 0.0, "z": 0.0, "elem": "N", "category": "organic", "model": 1},
        {"is_het": True, "name": "O1", "res_name": "LIG", "chain": "A", "resi": 900,
         "x": 1.4, "y": 0.0, "z": 0.0, "elem": "O", "category": "organic", "model": 1},
        # ASP OD1 at 4.8 A from N1 (within cutoff=6.0, but > 4.0 A physical salt-bridge cap)
        {"is_het": False, "name": "OD1", "res_name": "ASP", "chain": "A", "resi": 102,
         "x": -4.8, "y": 0.0, "z": 0.0, "elem": "O", "category": "polymer", "model": 1},
        # SER OG at 4.2 A from O1 (within cutoff=6.0, but > 3.5 A physical H-bond cap)
        {"is_het": False, "name": "OG", "res_name": "SER", "chain": "A", "resi": 195,
         "x": 5.6, "y": 0.0, "z": 0.0, "elem": "O", "category": "polymer", "model": 1},
    ]
    wide = analyze_ligand_interactions(far_atoms, cutoff=6.0)
    assert wide["counts"]["salt_bridge"] == 0
    assert wide["counts"]["hbond"] == 0


def test_project_ligand_2d_empty_list_with_return_axes():
    """Regression (QW-1 follow-up): project_ligand_2d([], return_axes=True) must return (empty, eye(3, 2))."""
    coords_only = project_ligand_2d([])
    assert isinstance(coords_only, np.ndarray)
    assert coords_only.shape == (0, 2)

    coords_2d, axes = project_ligand_2d([], return_axes=True)
    assert isinstance(coords_2d, np.ndarray) and coords_2d.shape == (0, 2)
    assert isinstance(axes, np.ndarray) and axes.shape == (3, 2)
    np.testing.assert_allclose(axes, np.eye(3, 2, dtype=float))
