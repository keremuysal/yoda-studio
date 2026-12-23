"""Unit and GUI integration tests for Trajectory & NMR Ensemble Player.

Covers:
1. Zero Qt imports in domain logic (yoda_core/trajectory.py).
2. Tensor Parsing Test: 10-model NMR PDB parsed into (10, N, 3) coordinate tensor.
3. Vectorized RMSD, pairwise RMSD, radius of gyration, and per-atom RMSF mathematics.
4. Timer Loop Test: Play starts timer, increments frame counter, wraps to 0 in loop mode,
   and pauses at final frame when loop mode is disabled.
5. No Actor Leak Test: Playing 100 frames via in-place GPU vertex update does not leak actors.
6. Controls Test: Rewind, End, Previous/Next frame, Scrubber slider, and FPS speed adjustments.
7. Multi-model mmCIF format support.
"""
import ast
import os
import sys
import numpy as np
import pytest
from PySide6.QtWidgets import QApplication

import app
from tests.helpers import helix_ca, ca_pdb, atom_line
from yoda_core.trajectory import (
    Trajectory,
    compute_frame_rmsd,
    compute_pairwise_rmsd,
    compute_radius_of_gyration,
    compute_rmsf,
)


def create_10_model_pdb_text(n_residues=12):
    """Generate a synthetic 10-model NMR PDB string with conformational shifts."""
    lines = []
    for m in range(1, 11):
        lines.append(f"MODEL     {m:4d}")
        # Phase and displacement change with model
        coords = helix_ca(n_residues, phase=0.2 * (m - 1))
        # Add a ligand atom to test hetatm inclusion
        lines.append(ca_pdb(coords, chain="A").strip())
        lines.append(atom_line(
            serial=100 + m,
            name="C1",
            res="LIG",
            chain="L",
            resi=1,
            x=10.0 + 0.5 * m,
            y=12.0 - 0.2 * m,
            z=5.0 + 0.1 * m,
            elem="C",
            het=True
        ))
        lines.append("ENDMDL")
    return "\n".join(lines) + "\n"


def test_trajectory_zero_qt_imports():
    """Verify yoda_core/trajectory.py has zero Qt dependencies at AST level."""
    path = os.path.join(os.path.dirname(os.path.dirname(__file__)), "yoda_core", "trajectory.py")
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


def test_tensor_parsing_10_models():
    """1. Tensör Ayrıştırma Testi: 10 modelli bir NMR PDB dosyasının 10 x N x 3 tensörüne ayrıştırılması."""
    n_res = 12
    pdb_txt = create_10_model_pdb_text(n_residues=n_res)
    traj = Trajectory.from_pdb_text(pdb_txt, filename="test_nmr.pdb")

    # Total atoms = 12 CA + 1 LIG = 13 atoms
    n_expected_atoms = n_res + 1
    assert traj.n_frames == 10
    assert traj.n_atoms == n_expected_atoms
    assert traj.coords.shape == (10, n_expected_atoms, 3)
    assert traj.coords.dtype == np.float32

    # Verify frame 0 RMSD relative to itself is strictly 0.0
    assert traj.rmsd_series.shape == (10,)
    assert traj.rmsd_series[0] == pytest.approx(0.0, abs=1e-5)

    # Subsequent models should have non-zero conformational RMSD
    for k in range(1, 10):
        assert traj.rmsd_series[k] > 0.01

    # Verify radius of gyration
    assert traj.rg_series.shape == (10,)
    for rg in traj.rg_series:
        assert rg > 0.0

    # Verify get_frame_coords and get_frame_atoms
    for k in (0, 4, 9):
        xyz_k = traj.get_frame_coords(k)
        assert xyz_k.shape == (n_expected_atoms, 3)
        np.testing.assert_allclose(xyz_k, traj.coords[k], atol=1e-5)

        atoms_k = traj.get_frame_atoms(k)
        assert len(atoms_k) == n_expected_atoms
        assert atoms_k[0]["model"] == k + 1
        assert atoms_k[0]["x"] == pytest.approx(float(traj.coords[k, 0, 0]), abs=1e-4)


def test_pairwise_rmsd_and_rmsf_math():
    """Verify pairwise RMSD symmetry and per-atom RMSF calculations."""
    pdb_txt = create_10_model_pdb_text(n_residues=8)
    traj = Trajectory.from_pdb_text(pdb_txt)

    # Pairwise RMSD matrix
    pw = traj.compute_pairwise_rmsd()
    assert pw.shape == (10, 10)
    # Diagonal must be 0
    np.testing.assert_allclose(np.diag(pw), 0.0, atol=1e-5)
    # Symmetry: pw[i, j] == pw[j, i]
    np.testing.assert_allclose(pw, pw.T, atol=1e-5)

    # RMSF per atom
    rmsf = traj.compute_rmsf()
    assert rmsf.shape == (traj.n_atoms,)
    assert np.all(rmsf >= 0.0)
    # Atoms that move should have positive fluctuation
    assert np.mean(rmsf) > 0.01


def test_timer_and_loop_behavior(qapp):
    """2. Zamanlayıcı Döngü Testi: Play butonuna basıldığında sayacın artması ve döngü modu davranışı."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer

    try:
        pdb_txt = create_10_model_pdb_text(n_residues=10)
        v.load_pdb_text(pdb_txt, "1NMR_TEST")

        assert v.trajectory is not None
        assert v.trajectory.n_frames == 10
        assert v.current_frame == 0
        assert v.player_bar.slider_scrubber.isEnabled()
        assert v.player_bar.btn_play.isEnabled()

        # 1. Play button starts playback timer
        assert not v.traj_timer.isActive()
        v.btn_play.click()
        assert v.traj_timer.isActive()
        assert v.btn_play.text() == "⏸"

        # 2. Timer tick increments frame counter
        v._on_traj_timer_tick()
        assert v.current_frame == 1
        assert v.slider_scrubber.value() == 1
        assert v.spin_model.value() == 2
        assert "Model 2/10" in v.last_load_info["label"]

        v._on_traj_timer_tick()
        assert v.current_frame == 2

        # 3. Loop Mode = ON: wrap around from final frame to 0
        v.btn_loop.setChecked(True)
        v.set_trajectory_frame(9)
        assert v.current_frame == 9
        assert v.traj_timer.isActive()

        v._on_traj_timer_tick()
        # Should wrap back to frame 0
        assert v.current_frame == 0
        assert v.slider_scrubber.value() == 0
        assert v.spin_model.value() == 1
        assert v.traj_timer.isActive()

        # 4. Loop Mode = OFF: pause playback at final frame
        v.btn_loop.setChecked(False)
        v.set_trajectory_frame(9)
        assert v.current_frame == 9

        v._on_traj_timer_tick()
        # Should stay at frame 9 and timer should stop
        assert v.current_frame == 9
        assert not v.traj_timer.isActive()
        assert v.btn_play.text() == "▶"

        # 5. Playback navigation buttons
        v.btn_rewind.click()
        assert v.current_frame == 0

        v.btn_end.click()
        assert v.current_frame == 9

        v.btn_step_back.click()
        assert v.current_frame == 8

        v.btn_step_fwd.click()
        assert v.current_frame == 9

        # 6. Scrubber slider direct seeking
        v.slider_scrubber.setValue(4)
        assert v.current_frame == 4
        assert "4/10" in v.lbl_traj_info.text() or "5/10" in v.lbl_traj_info.text()

        # 7. FPS slider alters timer interval
        v.slider_fps.setValue(60)
        assert v.slider_fps.value() == 60
        v.play_trajectory()
        assert v.traj_timer.interval() == 16  # 1000 // 60 = 16 ms

        v.slider_fps.setValue(10)
        assert v.traj_timer.interval() == 100  # 1000 // 10 = 100 ms
        v.pause_trajectory()

    finally:
        v.close()
        hw.close()


def test_no_actor_leak_during_100_frames(qapp):
    """3. Aktör Sızıntısı Olmaması: 100 kare oynatıldıktan sonra sahnedeki aktör sayısının sabit kalması."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer

    try:
        pdb_txt = create_10_model_pdb_text(n_residues=12)
        v.load_pdb_text(pdb_txt, "1NMR_LEAK_CHECK")

        # Initial baseline actor count
        initial_actors = len(v.plotter.renderer.actors)
        assert initial_actors >= 1
        main_actor_ref = v.main_mesh_actor
        assert main_actor_ref is not None

        # Play 100 frames continuously in loop mode
        v.btn_loop.setChecked(True)
        v.play_trajectory()

        for _ in range(100):
            v._on_traj_timer_tick()

        v.pause_trajectory()

        # Verify actor count has NOT changed by even 1 actor
        final_actors = len(v.plotter.renderer.actors)
        assert final_actors == initial_actors, (
            f"Actor leak detected! Initial: {initial_actors}, Final: {final_actors}"
        )
        # Ensure main_mesh_actor is still the exact same object
        assert v.main_mesh_actor is main_actor_ref

    finally:
        v.close()
        hw.close()


def test_single_model_fallback(qapp):
    """Verify single-model PDB disables playback controls gracefully."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer

    try:
        single_pdb = ca_pdb(helix_ca(10), chain="A")
        v.load_pdb_text(single_pdb, "SINGLE_MODEL")

        assert v.n_models == 1
        assert v.trajectory is None
        assert not v.player_bar.slider_scrubber.isEnabled()
        assert not v.player_bar.btn_play.isEnabled()
        assert not v.player_bar.btn_rewind.isEnabled()
        assert not v.player_bar.btn_end.isEnabled()

    finally:
        v.close()
        hw.close()


def test_mmcif_multi_model_trajectory():
    """Verify multi-model mmCIF format parsing into coordinate tensor."""
    cif_lines = [
        "data_TEST_NMR",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.pdbx_PDB_model_num",
    ]
    # 3 models, 4 atoms each
    for m in range(1, 4):
        for i in range(1, 5):
            cif_lines.append(
                f"ATOM {i} C CA . ALA A 1 {i} ? {i*2.0 + m} {i*1.5} {m*3.0} 1.00 20.00 {m}"
            )
    cif_text = "\n".join(cif_lines) + "\n"

    traj = Trajectory.from_structure_text(cif_text, filename_hint="test.cif")
    assert traj.n_frames == 3
    assert traj.n_atoms == 4
    assert traj.coords.shape == (3, 4, 3)
    assert traj.rmsd_series[0] == pytest.approx(0.0, abs=1e-5)
    assert traj.rmsd_series[1] > 0.0


def test_kabsch_aligned_vs_unaligned_rmsd_and_rmsf():
    """MV-1: Rigid translation/rotation gives >0 unaligned RMSD/RMSF but ~0 Kabsch-aligned RMSD/RMSF."""
    from yoda_core.structure_align import kabsch

    base = np.asarray(helix_ca(15), dtype=np.float32)  # (15, 3)
    # Build 5 frames: pure rigid-body rotations + translations
    frames = [base]
    for k in range(1, 5):
        ang = 0.4 * k
        c, s = np.cos(ang), np.sin(ang)
        rot = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=np.float32)
        shift = np.array([5.0 * k, -3.0 * k, 2.0 * k], dtype=np.float32)
        frames.append(base @ rot + shift)
    rigid_coords = np.stack(frames, axis=0)  # (5, 15, 3)

    # Unaligned (default align=False) detects the rigid displacement
    rmsd_unaligned = compute_frame_rmsd(rigid_coords, align=False)
    pw_unaligned = compute_pairwise_rmsd(rigid_coords, align=False)
    rmsf_unaligned = compute_rmsf(rigid_coords, align=False)
    assert np.all(rmsd_unaligned[1:] > 1.0)
    assert np.all(pw_unaligned[0, 1:] > 1.0)
    assert np.mean(rmsf_unaligned) > 1.0

    # Kabsch-aligned (align=True) eliminates rigid rotation + translation
    rmsd_aligned = compute_frame_rmsd(rigid_coords, align=True)
    pw_aligned = compute_pairwise_rmsd(rigid_coords, align=True)
    rmsf_aligned = compute_rmsf(rigid_coords, align=True)
    np.testing.assert_allclose(rmsd_aligned, 0.0, atol=1e-4)
    np.testing.assert_allclose(pw_aligned, 0.0, atol=1e-4)
    np.testing.assert_allclose(rmsf_aligned, 0.0, atol=1e-4)

    # Non-rigid deformation: aligned RMSD matches explicit Kabsch and is <= unaligned RMSD
    rng = np.random.default_rng(123)
    deformed = rigid_coords.copy()
    deformed[1:] += rng.normal(0.0, 0.5, size=deformed[1:].shape).astype(np.float32)
    def_unaligned = compute_frame_rmsd(deformed, align=False)
    def_aligned = compute_frame_rmsd(deformed, align=True)
    assert np.all(def_aligned[1:] > 0.05)
    assert np.all(def_aligned <= def_unaligned + 1e-5)

    for k in range(5):
        r, t = kabsch(deformed[k], deformed[0])
        expected = float(np.sqrt(np.mean(np.sum((deformed[k] @ r + t - deformed[0]) ** 2, axis=-1))))
        assert def_aligned[k] == pytest.approx(expected, abs=1e-4)

    pw_def_aligned = compute_pairwise_rmsd(deformed, align=True)
    np.testing.assert_allclose(pw_def_aligned, pw_def_aligned.T, atol=1e-5)
    np.testing.assert_allclose(pw_def_aligned[0], def_aligned, atol=1e-4)

    # Out-of-range ref_frame raises IndexError
    with pytest.raises(IndexError):
        compute_frame_rmsd(deformed, ref_frame=99)
    with pytest.raises(IndexError):
        compute_rmsf(deformed, align=True, ref_frame=99)


def test_pairwise_rmsd_gram_matches_bruteforce_and_low_memory():
    """MV-1: Gram-matrix pairwise RMSD matches brute force and avoids O(K^2 * M) memory blowup."""
    import tracemalloc

    rng = np.random.default_rng(99)
    small = rng.normal(0.0, 10.0, size=(12, 40, 3)).astype(np.float32)
    diff = small[:, None, :, :] - small[None, :, :, :]
    ref_pw = np.sqrt(np.mean(np.sum(diff ** 2, axis=-1), axis=-1)).astype(np.float32)
    got_pw = compute_pairwise_rmsd(small, align=False)
    np.testing.assert_allclose(got_pw, ref_pw, atol=1e-4, rtol=1e-4)

    # Scale / memory check: K=180, M=400 (old 4D tensor would require ~155 MB)
    large = rng.normal(0.0, 10.0, size=(180, 400, 3)).astype(np.float32)
    tracemalloc.start()
    pw_large = compute_pairwise_rmsd(large, align=False)
    _, peak_unaligned = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert pw_large.shape == (180, 180)
    np.testing.assert_allclose(np.diag(pw_large), 0.0, atol=1e-5)
    np.testing.assert_allclose(pw_large, pw_large.T, atol=1e-5)
    assert peak_unaligned < 32 * 1024 * 1024

    tracemalloc.start()
    pw_large_aligned = compute_pairwise_rmsd(large, align=True)
    _, peak_aligned = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert pw_large_aligned.shape == (180, 180)
    np.testing.assert_allclose(np.diag(pw_large_aligned), 0.0, atol=1e-5)
    np.testing.assert_allclose(pw_large_aligned, pw_large_aligned.T, atol=1e-5)
    assert peak_aligned < 32 * 1024 * 1024
