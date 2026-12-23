"""MV-2 Regression Tests: Async Compute Infrastructure, Stale Generation Guards,
Structure Caching, 256 MB LRU Trajectory VTK Cache, State Desync Fixes, and Clean Shutdown.
"""
import threading
import time
import numpy as np
import pytest
from PySide6.QtCore import QThreadPool

import app
from tests.helpers import atom_line, ca_pdb, helix_ca
from yoda_core.morphing import interpolate_conformations
from yoda_core.structure import parse_structure_text


def _wait_until(qapp, predicate, timeout_s: float = 5.0) -> bool:
    deadline = time.monotonic() + timeout_s
    while time.monotonic() < deadline:
        qapp.processEvents()
        if predicate():
            return True
        time.sleep(0.01)
    qapp.processEvents()
    return bool(predicate())


def _two_frame_pdb() -> str:
    """2-model PDB with CYS-CYS disulfide, LYS-ASP salt bridge, and ALA-GLY H-bond that move between models."""
    def _model_lines(shift: float) -> list[str]:
        return [
            atom_line(1, 'CA', 'ALA', 'A', 1, 0.0 + shift, 0.0, 0.0, elem='C'),
            atom_line(2, 'N', 'ALA', 'A', 1, 0.5 + shift, 0.0, 0.0, elem='N'),
            atom_line(3, 'CA', 'CYS', 'A', 2, 3.8 + shift, 0.0, 0.0, elem='C'),
            atom_line(4, 'SG', 'CYS', 'A', 2, 4.0 + shift, 1.0, 0.0, elem='S'),
            atom_line(5, 'CA', 'CYS', 'A', 3, 7.6 + shift, 0.0, 0.0, elem='C'),
            atom_line(6, 'SG', 'CYS', 'A', 3, 6.05 + shift, 1.0, 0.0, elem='S'),
            atom_line(7, 'CA', 'LYS', 'A', 4, 11.4 + shift, 0.0, 0.0, elem='C'),
            atom_line(8, 'NZ', 'LYS', 'A', 4, 12.0 + shift, 2.0, 0.0, elem='N'),
            atom_line(9, 'CA', 'ASP', 'A', 5, 15.2 + shift, 0.0, 0.0, elem='C'),
            atom_line(10, 'OD1', 'ASP', 'A', 5, 15.0 + shift, 2.0, 0.0, elem='O'),
            atom_line(11, 'CA', 'GLY', 'A', 6, 19.0 + shift, 0.0, 0.0, elem='C'),
            atom_line(12, 'O', 'GLY', 'A', 6, 3.35 + shift, 0.0, 0.0, elem='O'),
        ]

    return (
        "MODEL        1\n" + "\n".join(_model_lines(0.0)) + "\nENDMDL\n"
        "MODEL        2\n" + "\n".join(_model_lines(4.0)) + "\nENDMDL\n"
    )


# =========================================================================
# 1. ComputeWorker & CancelToken Unit Tests
# =========================================================================

def test_compute_worker_result_cancel_and_error(qapp):
    pool = QThreadPool()
    try:
        # 1a. Normal success
        got = []
        tok1 = app.CancelToken(generation=7)
        w1 = app.ComputeWorker(lambda a, b: a + b, 19, 23, generation=7, cancel_token=tok1)
        w1.signals.result_ready.connect(lambda g, res: got.append((g, res)))
        pool.start(w1)
        assert _wait_until(qapp, lambda: len(got) == 1)
        assert got[0] == (7, 42)

        # 1b. Pre-cancelled token skips execution completely
        ran = []
        cancelled = []
        tok2 = app.CancelToken(generation=8)
        tok2.cancel()
        w2 = app.ComputeWorker(lambda: ran.append(1), generation=8, cancel_token=tok2)
        w2.signals.cancelled.connect(lambda g: cancelled.append(g))
        pool.start(w2)
        assert _wait_until(qapp, lambda: len(cancelled) == 1)
        assert ran == []
        assert cancelled == [8]

        # 1c. Mid-flight cooperative cancellation via token.check()
        started = threading.Event()
        cancelled_mid = []
        errors_mid = []
        tok3 = app.CancelToken(generation=9)

        def _coop_task(cancel_token):
            started.set()
            for _ in range(200):
                cancel_token.check()
                time.sleep(0.005)
            return "should_not_finish"

        w3 = app.ComputeWorker(_coop_task, generation=9, cancel_token=tok3, pass_token=True)
        w3.signals.cancelled.connect(lambda g: cancelled_mid.append(g))
        w3.signals.error.connect(lambda g, e: errors_mid.append((g, e)))
        pool.start(w3)
        assert started.wait(timeout=2.0)
        tok3.cancel()
        assert _wait_until(qapp, lambda: len(cancelled_mid) == 1)
        assert errors_mid == []

        # 1d. Uncancelled exception emits error signal
        errs = []
        w4 = app.ComputeWorker(lambda: 1 / 0, generation=10)
        w4.signals.error.connect(lambda g, msg: errs.append((g, msg)))
        pool.start(w4)
        assert _wait_until(qapp, lambda: len(errs) == 1)
        assert errs[0][0] == 10
        assert "division by zero" in errs[0][1]
    finally:
        pool.waitForDone(3000)


# =========================================================================
# 2. Stale Generation Guard & Async Viewer / MSA / Morph Pipelines
# =========================================================================

def test_async_rebuild_scene_drops_stale_generation(qapp, monkeypatch):
    """A slow earlier async rebuild_scene must NOT overwrite a newer rebuild_scene."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        v.load_pdb_text(ca_pdb(helix_ca(10), chain="A"), "1STALE")

        gate = threading.Event()
        real_build_mesh = app.build_mesh
        call_count = [0]

        def _controlled_build_mesh(atoms, bonds, active_indices, params, **kwargs):
            call_count[0] += 1
            if call_count[0] == 1:
                gate.wait(timeout=3.0)
            return real_build_mesh(atoms, bonds, active_indices, params, **kwargs)

        monkeypatch.setattr(app, "build_mesh", _controlled_build_mesh)

        # Start slow async job #1 (Spacefill, rep=2)
        v.combo_rep.blockSignals(True)
        v.combo_rep.setCurrentIndex(2)
        v.combo_rep.blockSignals(False)
        v.rebuild_scene(async_build=True)
        gen1 = v._scene_gen

        # Immediately trigger newer sync job #2 (Cartoon, rep=0)
        v.combo_rep.blockSignals(True)
        v.combo_rep.setCurrentIndex(0)
        v.combo_rep.blockSignals(False)
        v.rebuild_scene(async_build=False)
        gen2 = v._scene_gen
        assert gen2 > gen1
        newest_mesh_result = v.current_mesh_result
        newest_actor = v.main_mesh_actor

        # Release slow job #1 and let thread pool drain
        gate.set()
        assert v.thread_pool.waitForDone(3000)
        qapp.processEvents()

        # Stale job #1 must have been ignored; newest actor/result remain intact
        assert v.current_mesh_result is newest_mesh_result
        assert v.main_mesh_actor is newest_actor
    finally:
        v.close()
        hw.close()


def test_async_load_report_msa_and_morph_pipelines(qapp):
    """Verify async load_pdb_text, show_structure_report, MSAWindow.run_msa, and MorphDialog.generate_morph."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        # 1. Async load_pdb_text
        pdb_txt = ca_pdb(helix_ca(10), chain="A")
        v.load_pdb_text(pdb_txt, "1ASYNC", async_load=True)
        assert _wait_until(qapp, lambda: len(v.atoms) == 10 and v.main_mesh_actor is not None)
        assert v.last_load_info["base_label"] == "1ASYNC"

        # 2. Async show_structure_report
        v.show_structure_report(async_report=True)
        dlg = v._last_report_dialog
        assert dlg is not None and dlg.isVisible()
        browser = dlg.findChild(app.QTextBrowser)
        assert _wait_until(qapp, lambda: "Radius of Gyration" in browser.toPlainText())
        dlg.close()

        # 3. Async MSAWindow.run_msa
        hw.open_msa()
        mw = hw.msa_window
        mw.txt_fasta.setPlainText(">S1\nMVLSPADKTNVKAAW\n>S2\nMVLSGEDKSNIKAAW\n>S3\nMVHLTPEEKSAVTAL")
        mw.run_msa(async_run=True)
        assert _wait_until(qapp, lambda: mw.last_aligned is not None and mw.btn_exp_clustal.isEnabled())
        assert "CLUSTAL multiple sequence alignment" in mw.txt_browser.toPlainText()
        mw.close()

        # 4. Async MorphDialog.generate_morph
        atoms_a, _ = parse_structure_text(ca_pdb(helix_ca(8, phase=0.0), chain="A"))
        atoms_b, _ = parse_structure_text(ca_pdb(helix_ca(8, phase=0.5), chain="A"))
        mdlg = app.MorphDialog(v, atoms_A=atoms_a, atoms_B=atoms_b, lang="en")
        mdlg.spin_frames.setValue(6)
        mdlg.generate_morph(async_run=True)
        assert _wait_until(qapp, lambda: mdlg.morph_result is not None and mdlg.btn_preview.isEnabled())
        assert mdlg.morph_result.n_frames == 6
        mdlg.close()
    finally:
        v.close()
        hw.close()


# =========================================================================
# 3. Slider Debounce & Structure-Based Caching
# =========================================================================

def test_slider_debounce_and_structure_caching(qapp, monkeypatch):
    """Verify 100-150 ms slider debounce and structure-keyed caching for interactions and SASA."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        assert 100 <= v.rebuild_timer.interval() <= 150

        v.load_pdb_text(_two_frame_pdb(), "1CACHE")

        inter_calls = [0]
        sasa_calls = [0]
        real_inter = app.detect_non_covalent_interactions
        real_sasa = app.compute_sasa

        def _spy_inter(atoms):
            inter_calls[0] += 1
            return real_inter(atoms)

        def _spy_sasa(atoms):
            sasa_calls[0] += 1
            return real_sasa(atoms)

        monkeypatch.setattr(app, "detect_non_covalent_interactions", _spy_inter)
        monkeypatch.setattr(app, "compute_sasa", _spy_sasa)

        # First call computes, second call hits cache
        r1 = v.get_cached_interactions()
        r2 = v.get_cached_interactions()
        assert r1 is r2
        assert inter_calls[0] == 1

        s1 = v.get_cached_sasa()
        s2 = v.get_cached_sasa()
        assert s1 is s2
        assert sasa_calls[0] == 1

        # Changing atom coordinates produces a new cache key and recomputes
        v.atoms[0]['x'] += 2.5
        r3 = v.get_cached_interactions()
        s3 = v.get_cached_sasa()
        assert inter_calls[0] == 2
        assert sasa_calls[0] == 2
        assert r3 is not r1
        assert s3 is not s1
    finally:
        v.close()
        hw.close()


# =========================================================================
# 4. 256 MB LRU _trajectory_vtk_cache Eviction Tests
# =========================================================================

def test_trajectory_vtk_cache_256mb_default_and_lru_eviction():
    """Verify default 256 MB cap, LRU promotion on get(), eviction order, and strict byte bound."""
    default_cache = app.TrajectoryVTKCache()
    assert default_cache.max_bytes == 256 * 1024 * 1024

    # Small 1000-byte budget to test LRU behavior deterministically
    cache = app.TrajectoryVTKCache(max_bytes=1000)
    a0 = np.zeros(100, dtype=np.float32)  # 400 bytes
    a1 = np.ones(100, dtype=np.float32)   # 400 bytes
    a2 = np.full(100, 2.0, dtype=np.float32)  # 400 bytes

    assert cache.put(0, a0) is True
    assert cache.put(1, a1) is True
    assert cache.current_bytes == 800
    assert 0 in cache and 1 in cache

    # Promote key 0 to most-recently-used -> key 1 is now oldest
    assert cache.get(0) is a0

    # Insert key 2 (400 bytes): total would be 1200 > 1000 -> evicts key 1, keeps 0 and 2
    assert cache.put(2, a2) is True
    assert 1 not in cache
    assert 0 in cache and 2 in cache
    assert cache.current_bytes == 800 <= cache.max_bytes

    # Oversized single item (> max_bytes) is rejected without violating invariant
    huge = np.zeros(500, dtype=np.float32)  # 2000 bytes
    assert cache.put(99, huge) is False
    assert 99 not in cache
    assert cache.current_bytes <= cache.max_bytes

    cache.clear()
    assert len(cache) == 0
    assert cache.current_bytes == 0


# =========================================================================
# 5. State Desync Fixes (load_morph_trajectory, _apply_frame_points, add_smiles_ligand)
# =========================================================================

def test_load_morph_trajectory_clears_stale_state(qapp):
    """load_morph_trajectory must reset raw_structure_text, last_parse_report, ruler, selection, and refresh seq_inspector."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        pdb_header = (
            "HEADER    HYDROLASE                               01-JAN-25   9OLD              \n"
            "EXPDTA    X-RAY DIFFRACTION                                                     \n"
            + ca_pdb(helix_ca(10), chain="A")
        )
        v.load_pdb_text(pdb_header, "9OLD")
        v.set_ruler_atoms([0, 1])
        v.selected_indices = {0, 1, 2}
        v.render_selection()
        assert v.raw_structure_text != ""
        assert v.last_parse_report is not None
        assert len(v.ruler_selected_atoms) == 2
        assert len(v.selected_indices) == 3

        # Generate a 6-residue morph on Chain B
        atoms_a, _ = parse_structure_text(ca_pdb(helix_ca(6, phase=0.0), chain="B"))
        atoms_b, _ = parse_structure_text(ca_pdb(helix_ca(6, phase=0.4), chain="B"))
        morph_res = interpolate_conformations(atoms_a, atoms_b, n_frames=5)

        v.load_morph_trajectory(morph_res)
        v.pause_trajectory()

        assert v.raw_structure_text == ""
        assert v.last_parse_report is None
        assert v.ruler_selected_atoms == []
        assert v.selected_indices == set()
        assert v.selection_actor is None
        assert v.ruler_actors == []
        assert v.seq_inspector.current_chain == "B"
        assert len(v.seq_inspector.cells) == 6
    finally:
        v.close()
        hw.close()


def test_apply_frame_points_syncs_overlays_and_handles_surface_mode(qapp):
    """_apply_frame_points must keep selection, interactions, ruler, highlight, silhouette in sync and handle REP_SURFACE."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        v.load_pdb_text(_two_frame_pdb(), "2FRM")

        # Enable Toon/Silhouette shader (3), selection, interactions, ruler, and hover highlight
        v.combo_shader.blockSignals(True)
        v.combo_shader.setCurrentIndex(3)
        v.combo_shader.blockSignals(False)
        v.rebuild_scene()

        v.selected_indices = {0, 1}
        v.render_selection()
        v.chk_interactions.setChecked(True)
        v.set_ruler_atoms([0, 1])
        v.show_residue_hover_highlight(0)

        assert v.silhouette_actor is not None
        assert v.selection_actor is not None
        assert len(v.interactions_actors) >= 1
        assert len(v.ruler_actors) >= 1
        assert v.highlight_actor is not None

        pos_before = np.array(v.highlight_actor.GetPosition(), dtype=float)
        actors_before = len(v.plotter.renderer.actors)

        # Advance to frame 1 (shifted by +4.0 in X)
        v.set_trajectory_frame(1)

        pos_after = np.array(v.highlight_actor.GetPosition(), dtype=float)
        assert pos_after[0] == pytest.approx(pos_before[0] + 4.0, abs=1e-3)
        assert len(v.plotter.renderer.actors) == actors_before
        assert v.selection_actor is not None
        assert len(v.interactions_actors) >= 1
        assert len(v.ruler_actors) >= 1
        assert v.silhouette_actor is not None

        # Variable topology mode: REP_SURFACE (index 3)
        v.combo_rep.blockSignals(True)
        v.combo_rep.setCurrentIndex(3)
        v.combo_rep.blockSignals(False)
        v.rebuild_scene()
        surf_actors_before = len(v.plotter.renderer.actors)
        v.set_trajectory_frame(0)
        v.set_trajectory_frame(1)
        assert len(v.plotter.renderer.actors) == surf_actors_before
    finally:
        v.close()
        hw.close()


def test_add_smiles_ligand_invalidates_trajectory_and_avoids_26_chain_collision(qapp, monkeypatch):
    """add_smiles_ligand must invalidate self.trajectory and never collide when all 26 A-Z chains exist."""
    from PySide6.QtWidgets import QMessageBox
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: QMessageBox.Ok)

    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        # 1. Load a 2-model trajectory first
        v.load_pdb_text(_two_frame_pdb(), "2MOD_TRAJ")
        assert v.trajectory is not None
        assert v.n_models == 2

        # Populate all 26 uppercase chain IDs A..Z in v.atoms
        all_upper = list("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
        v.atoms = [
            {
                'serial': i + 1, 'name': 'CA', 'res_name': 'ALA', 'elem': 'C',
                'chain': ch, 'resi': 1, 'icode': '', 'x': float(i * 3.0), 'y': 0.0, 'z': 0.0,
                'bfactor': 20.0, 'category': 'polymer', 'is_het': False, 'is_ca': True,
                'is_nucleic': False, 'ss': 'C', 'model': 1,
            }
            for i, ch in enumerate(all_upper)
        ]

        lig = app.build_ligand_from_smiles("CC", res_name="ETH")
        v.add_smiles_ligand(lig, label="ETH")

        # Trajectory must be invalidated
        assert v.trajectory is None
        assert v.n_models == 1
        assert not v.spin_model.isEnabled()
        assert not v.player_bar.btn_play.isEnabled()

        # New ligand chain must NOT collide with any of A..Z
        new_lig_chains = {a['chain'] for a in v.atoms if a.get('res_name') == 'ETH'}
        assert len(new_lig_chains) == 1
        assigned_chain = next(iter(new_lig_chains))
        assert assigned_chain not in set(all_upper)
    finally:
        v.close()
        hw.close()


# =========================================================================
# 6. closeEvent Clean Worker Cancellation & waitForDone
# =========================================================================

def test_close_event_cancels_and_waits_for_thread_pool_workers(qapp):
    """ViewerWindow.closeEvent must cancel active tokens and wait for QThreadPool workers cleanly."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer

    started = threading.Event()
    finished_cleanly = threading.Event()
    gen, tok = v._next_generation('scene')

    def _blocking_job(cancel_token):
        started.set()
        while not cancel_token.is_cancelled():
            time.sleep(0.01)
        finished_cleanly.set()
        return None

    worker = app.ComputeWorker(_blocking_job, generation=gen, cancel_token=tok, pass_token=True)
    v.thread_pool.start(worker)
    assert started.wait(timeout=2.0)

    v.close()
    assert tok.is_cancelled()
    assert finished_cleanly.is_set()
    assert v.thread_pool.activeThreadCount() == 0
    hw.close()
