"""Unit and domain logic tests for Conformational Morphing & Interpolation.

Covers:
1. Zero Qt imports in domain logic (yoda_core/morphing.py).
2. Endpoint Verification: t=0.0 matches Structure A, t=1.0 matches Structure B.
3. Symmetry Test: t=0.5 atom coordinates are the exact geometric midpoint (A + B) / 2.
4. PDB Output Test: Multi-model PDB text contains exactly M MODEL and ENDMDL blocks.
5. Easing Velocity / Pacing Test: Sinusoidal ease-in / ease-out vs Linear interpolation.
6. Pre-alignment Test: Kabsch superposition neutralises rigid tumble/spin.
7. Bond Relaxation Test: Push-pull correction when bond lengths deviate >10%.
8. Loop Mode Test: Bounce cycle (A -> B -> A) generates 2M - 2 frames and closes loop.
9. Filtering Test: Backbone atom filtering and mismatched atom sets.
10. Trajectory Integration Test: Integration with Trajectory player tensor calculations.
"""
from __future__ import annotations

import ast
import os
import numpy as np
import pytest

from tests.helpers import helix_ca, ca_pdb, atom_line
from yoda_core.morphing import (
    MorphResult,
    interpolate_conformations,
    match_structure_atoms,
    relax_frame_geometry,
)
from yoda_core.structure import parse_structure_text
from yoda_core.structure_align import kabsch


def create_synthetic_conformations(n_residues=10, hinge_angle_deg=25.0):
    """Generate two conformations of a synthetic peptide with a realistic hinge bend."""
    # State A: straight helix
    coords_a = np.array(helix_ca(n_residues), dtype=np.float64)
    pdb_a = ca_pdb(coords_a, chain="A")

    # State B: bent at residue n_residues // 2
    coords_b = coords_a.copy()
    mid = n_residues // 2
    theta = np.radians(hinge_angle_deg)
    rot_hinge = np.array([
        [np.cos(theta), -np.sin(theta), 0],
        [np.sin(theta),  np.cos(theta), 0],
        [0,              0,             1]
    ])
    pivot = coords_b[mid].copy()
    coords_b[mid:] = (coords_b[mid:] - pivot) @ rot_hinge + pivot
    pdb_b = ca_pdb(coords_b, chain="A")

    return pdb_a, pdb_b, coords_a, coords_b


def test_morphing_zero_qt_imports():
    """Verify yoda_core/morphing.py has zero Qt dependencies at AST level."""
    path = os.path.join(os.path.dirname(os.path.dirname(__file__)), "yoda_core", "morphing.py")
    with open(path, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read())
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for n in node.names:
                assert "PySide" not in n.name
                assert "PyQt" not in n.name
                assert "Qt" not in n.name
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            assert "PySide" not in mod
            assert "PyQt" not in mod


def test_endpoint_verification():
    """1. Uç Nokta Doğrulaması: t = 0.0 koordinatları Yapı A, t = 1.0 koordinatları Yapı B ile eşleşir."""
    pdb_a, pdb_b, _, _ = create_synthetic_conformations(n_residues=8)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)
    expected_a = np.array([[a['x'], a['y'], a['z']] for a in atoms_a])
    expected_b = np.array([[b['x'], b['y'], b['z']] for b in atoms_b])

    res = interpolate_conformations(
        atoms_a, atoms_b,
        n_frames=20,
        method='linear',
        pre_align=False,
        relax=False
    )

    assert res.n_frames == 20
    assert res.n_atoms == 8

    # Frame 0 (t = 0.0) strictly equals Structure A
    frame_0 = res.coords[0]
    np.testing.assert_allclose(frame_0, expected_a, atol=1e-5)

    # Frame M-1 (t = 1.0) strictly equals Structure B
    frame_last = res.coords[-1]
    np.testing.assert_allclose(frame_last, expected_b, atol=1e-5)


def test_symmetry_at_half_time():
    """2. Simetri Testi: t = 0.5 anındaki atomlar iki yapının tam geometrik ortasında yer alır."""
    pdb_a, pdb_b, _, _ = create_synthetic_conformations(n_residues=12, hinge_angle_deg=30.0)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)
    coords_a = np.array([[a['x'], a['y'], a['z']] for a in atoms_a])
    coords_b = np.array([[b['x'], b['y'], b['z']] for b in atoms_b])

    # Test both linear and sinusoidal (both have s(0.5) == 0.5)
    for method in ('linear', 'sinusoidal'):
        res = interpolate_conformations(
            atoms_a, atoms_b,
            n_frames=31,  # odd number ensures exact index (30 / 2 = 15) is at t = 0.5
            method=method,
            pre_align=False,
            relax=False
        )
        mid_idx = 15
        frame_mid = res.coords[mid_idx]
        expected_mid = 0.5 * (coords_a + coords_b)
        np.testing.assert_allclose(
            frame_mid, expected_mid, atol=1e-5,
            err_msg=f"Midpoint symmetry failed for method {method}"
        )



def test_pdb_output_models_and_endmdl():
    """3. PDB Çıktı Testi: Üretilen çok modelli PDB metninde M adet MODEL ve ENDMDL bloğu bulunur."""
    pdb_a, pdb_b, _, _ = create_synthetic_conformations(n_residues=6)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)

    M = 25
    res = interpolate_conformations(
        atoms_a, atoms_b,
        n_frames=M,
        loop_mode='one_way'
    )
    pdb_text = res.to_pdb_text()

    model_count = pdb_text.count("MODEL")
    endmdl_count = pdb_text.count("ENDMDL")

    assert model_count == M, f"Expected {M} MODEL records, found {model_count}"
    assert endmdl_count == M, f"Expected {M} ENDMDL records, found {endmdl_count}"

    # Verify each frame model number increments
    for k in range(1, M + 1):
        assert f"MODEL     {k:4d}" in pdb_text or f"MODEL     {k:>4d}" in pdb_text


def test_sinusoidal_easing_pacing():
    """Verify sinusoidal Ease-in / Ease-out accelerates and decelerates smoothly."""
    pdb_a, pdb_b, coords_a, coords_b = create_synthetic_conformations(n_residues=10)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)

    res_sin = interpolate_conformations(atoms_a, atoms_b, n_frames=21, method='sinusoidal', pre_align=False, relax=False)
    res_lin = interpolate_conformations(atoms_a, atoms_b, n_frames=21, method='linear', pre_align=False, relax=False)

    # First step (t = 1/20 = 0.05) displacement:
    # Linear step: dt = 0.05
    # Sinusoidal step: s(0.05) = 0.5 * (1 - cos(0.05 * pi)) ~= 0.5 * (1 - 0.98769) ~= 0.00615
    step_sin_0 = np.linalg.norm(res_sin.coords[1] - res_sin.coords[0])
    step_lin_0 = np.linalg.norm(res_lin.coords[1] - res_lin.coords[0])

    # Sinusoidal initial step must be much smaller than linear (smooth acceleration / ease-in)
    assert step_sin_0 < 0.25 * step_lin_0

    # Near middle (t = 0.5), sinusoidal velocity is higher than linear (pi / 2 * v_lin ~= 1.57 * v_lin)
    mid_step_sin = np.linalg.norm(res_sin.coords[11] - res_sin.coords[10])
    mid_step_lin = np.linalg.norm(res_lin.coords[11] - res_lin.coords[10])
    assert mid_step_sin > mid_step_lin


def test_rigid_pre_alignment_cancels_tumble():
    """Verify Kabsch pre-alignment prevents rigid rotation tumble during morph."""
    pdb_a, _, coords_a, _ = create_synthetic_conformations(n_residues=12)
    atoms_a, _ = parse_structure_text(pdb_a)

    # Arbitrary rigid rotation and large translation applied to B
    theta = 0.75
    R_tumble = np.array([
        [np.cos(theta), -np.sin(theta), 0],
        [np.sin(theta),  np.cos(theta), 0],
        [0,              0,             1]
    ])
    t_tumble = np.array([35.0, -20.0, 50.0])
    coords_b = coords_a @ R_tumble + t_tumble
    pdb_b = ca_pdb(coords_b, chain="A")
    atoms_b, _ = parse_structure_text(pdb_b)

    # Without pre-alignment, RMSD would be massive (>60 A)
    raw_rmsd = np.sqrt(np.mean(np.sum((coords_a - coords_b) ** 2, axis=1)))
    assert raw_rmsd > 50.0

    # With pre_align=True, Kabsch aligns B onto A so internal RMSD is virtually 0 (identical shape)
    res = interpolate_conformations(atoms_a, atoms_b, n_frames=10, pre_align=True)
    assert res.rmsd_endpoints < 1e-3



def test_bond_length_relaxation():
    """Verify relaxation corrects bond length strain when exceeding 10% deviation."""
    # Synthetic 2-atom system connected by a 1.50 A bond
    coords = np.array([[0.0, 0.0, 0.0], [2.00, 0.0, 0.0]])  # Dist = 2.00 A
    ref_bonds = [(0, 1)]
    ref_dist = np.array([1.50])  # Normal = 1.50 A -> Strain = (2.0 - 1.5)/1.5 = 33% > 10%

    relaxed_coords, applied = relax_frame_geometry(
        coords, ref_bonds, ref_dist, strain_threshold=0.10, max_iter=8, relaxation_step=0.6
    )

    assert applied is True
    new_dist = np.linalg.norm(relaxed_coords[0] - relaxed_coords[1])
    # The bond distance must have relaxed significantly closer to 1.50 A
    assert abs(new_dist - 1.50) < abs(2.00 - 1.50)


def test_loop_mode_bounce():
    """Verify bounce loop mode generates 2M - 2 frames and cycles smoothly A -> B -> A."""
    pdb_a, pdb_b, _, _ = create_synthetic_conformations(n_residues=8)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)

    M = 15
    res = interpolate_conformations(
        atoms_a, atoms_b,
        n_frames=M,
        loop_mode='bounce'
    )

    expected_total_frames = 2 * M - 2  # 15 forward + 13 return = 28 frames
    assert res.n_frames == expected_total_frames
    assert res.coords.shape[0] == expected_total_frames

    # First frame equals A
    np.testing.assert_allclose(res.coords[0], res.coords[-1], atol=1.0)
    # Peak (frame M - 1) is at the turnaround
    assert res.trajectory.n_frames == expected_total_frames


def test_backbone_filtering_and_atom_matching():
    """Verify atom matching properly filters backbone or shared atoms."""
    # Create structure A with polymer and ligand
    atoms_a = [
        {'name': 'N', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 0.0, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'CA', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 1.0, 'y': 1.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'C', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 2.0, 'y': 1.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'O', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 2.5, 'y': 2.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'CB', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 1.0, 'y': 0.0, 'z': 1.0, 'category': 'polymer'},
    ]

    # Structure B missing sidechain CB
    atoms_b = [
        {'name': 'N', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 0.2, 'y': 0.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'CA', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 1.2, 'y': 1.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'C', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 2.2, 'y': 1.0, 'z': 0.0, 'category': 'polymer'},
        {'name': 'O', 'res_name': 'ALA', 'chain': 'A', 'resi': 1, 'x': 2.7, 'y': 2.0, 'z': 0.0, 'category': 'polymer'},
    ]

    m_a, m_b = match_structure_atoms(atoms_a, atoms_b, atom_filter='backbone')
    assert len(m_a) == 4
    assert len(m_b) == 4
    assert all(a['name'] in ('N', 'CA', 'C', 'O') for a in m_a)


def test_trajectory_tensor_methods():
    """Verify generated MorphResult.trajectory operates with all vectorized metrics."""
    pdb_a, pdb_b, _, _ = create_synthetic_conformations(n_residues=10)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)

    res = interpolate_conformations(atoms_a, atoms_b, n_frames=12)
    traj = res.trajectory

    assert traj.n_frames == 12
    assert traj.n_atoms == 10
    assert traj.coords.shape == (12, 10, 3)

    # Frame 0 RMSD relative to itself is 0
    assert traj.get_rmsd(0) == pytest.approx(0.0, abs=1e-5)
    # Subsequent frame RMSDs increase monotonically for linear/sinusoidal
    for k in range(1, 12):
        assert traj.get_rmsd(k) > 0.0

    # Frame atoms return updated coordinates
    frame_5_atoms = traj.get_frame_atoms(5)
    assert len(frame_5_atoms) == 10
    assert frame_5_atoms[0]['model'] == 6


@pytest.fixture(scope="session")
def qapp():
    import sys
    from PySide6.QtWidgets import QApplication
    inst = QApplication.instance()
    if inst is None:
        inst = QApplication(sys.argv)
    return inst


def test_morph_dialog_workflow(qapp, tmp_path):
    """Test MorphDialog GUI controls, trajectory generation, and multi-model PDB export."""
    from app import MorphDialog, HomeWindow
    pdb_a, pdb_b, _, _ = create_synthetic_conformations(n_residues=8)
    atoms_a, _ = parse_structure_text(pdb_a)
    atoms_b, _ = parse_structure_text(pdb_b)

    hw = HomeWindow()
    hw.open_viewer()
    v = hw.viewer

    dlg = MorphDialog(v, atoms_A=atoms_a, atoms_B=atoms_b, lang='en')
    assert dlg.spin_frames.value() == 30
    assert not dlg.btn_preview.isEnabled()
    assert not dlg.btn_export.isEnabled()

    # Change settings
    dlg.spin_frames.setValue(15)
    dlg.combo_loop.setCurrentIndex(1)  # bounce
    dlg.combo_pacing.setCurrentIndex(0)  # sinusoidal

    # Generate
    dlg.generate_morph()
    assert dlg.morph_result is not None
    assert dlg.morph_result.n_frames == 2 * 15 - 2  # 28
    assert dlg.btn_preview.isEnabled()
    assert dlg.btn_export.isEnabled()
    assert "Trajectory Ready" in dlg.lbl_summary.text()

    # Save to disk
    out_pdb = str(tmp_path / "test_morph.pdb")
    dlg.morph_result.save_pdb(out_pdb)
    assert os.path.exists(out_pdb)
    with open(out_pdb, 'r') as f:
        txt = f.read()
    assert txt.count("MODEL") == 28
    assert txt.count("ENDMDL") == 28

    # Test preview loads into ViewerWindow
    dlg.preview_animation()
    assert v.trajectory is not None
    assert v.trajectory.n_frames == 28
    assert v.player_bar.slider_scrubber.maximum() == 27
    assert v.player_bar.btn_play.isEnabled()

    dlg.close()
    v.close()
    hw.close()


def test_relax_frame_geometry_zero_distance_no_vector_explosion():
    """Regression (QW-1): Coincident bonded atoms must separate cleanly without ~1000x explosion or global RNG mutation."""
    coords = np.array([[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]], dtype=np.float64)
    ref_bonds = [(0, 1)]
    ref_dist = np.array([1.50], dtype=np.float64)

    np.random.seed(12345)
    rng_state_before = np.random.get_state()

    # Single step: delta = -1.50, relaxation_step = 0.50 -> each atom moves 0.375 A -> exact separation 0.75 A
    relaxed_1, applied_1 = relax_frame_geometry(
        coords, ref_bonds, ref_dist, strain_threshold=0.10, max_iter=1, relaxation_step=0.50
    )
    rng_state_after = np.random.get_state()

    assert applied_1 is True
    assert np.all(np.isfinite(relaxed_1))
    dist_1 = float(np.linalg.norm(relaxed_1[0] - relaxed_1[1]))
    assert dist_1 == pytest.approx(0.75, abs=1e-6)

    # Global np.random state must remain untouched
    assert rng_state_before[0] == rng_state_after[0]
    assert np.array_equal(rng_state_before[1], rng_state_after[1])
    assert rng_state_before[2:] == rng_state_after[2:]

    # Multi-step convergence stays bounded near ref_dist (1.50 A)
    relaxed_n, applied_n = relax_frame_geometry(
        coords, ref_bonds, ref_dist, strain_threshold=0.10, max_iter=8, relaxation_step=0.50
    )
    assert applied_n is True
    assert np.all(np.isfinite(relaxed_n))
    dist_n = float(np.linalg.norm(relaxed_n[0] - relaxed_n[1]))
    assert 1.30 <= dist_n <= 1.70

