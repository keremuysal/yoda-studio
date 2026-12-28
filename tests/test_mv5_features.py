"""Regression tests for MV-5:
- mmCIF (>99,999 atoms & multi-char chains) and SDF (V2000/V3000) writers
- TrajectoryAnalysisDialog (pure PySide6 QPainter RMSD/Rg/RMSF/Pairwise Heatmap)
- ExportController structure (PDB/mmCIF/SDF) & animation (GIF + MP4 warning)
- StructureReportBuilder HTML / CSV / Qt-native QPrinter PDF exports
- BlastWindow TSV export & Open Hit in 3D Viewer
- 3D visualization controls (opacity, Z-clipping, ortho camera, 3D ruler labels) & actor leak-freedom
"""
from __future__ import annotations

import os
from unittest.mock import MagicMock, patch

import numpy as np
import pytest
from PIL import Image
from PySide6.QtWidgets import QMessageBox

import yoda_core.io as yio
import yoda_core.structure as ystruct
from yoda_core.io.mmcif import format_mmcif, parse_mmcif_text
from yoda_core.io.sdf import format_sdf
from yoda_core.trajectory import Trajectory
from yoda_ui.dialogs.trajectory_analysis import TrajectoryAnalysisDialog
from yoda_ui.viewer import export_controller as exp_mod
from yoda_ui.windows.blast import BlastWindow, extract_pdb_id, format_blast_tsv
from yoda_ui.windows.viewer import ViewerWindow


MINI_MULTI_MODEL_PDB = """\
MODEL        1
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 20.00           O
ATOM      5  N   GLY A   2       3.320   1.520   0.000  1.00 20.00           N
ATOM      6  CA  GLY A   2       3.980   2.810   0.000  1.00 20.00           C
ATOM      7  C   GLY A   2       5.490   2.700   0.000  1.00 20.00           C
ATOM      8  O   GLY A   2       6.050   1.610   0.000  1.00 20.00           O
ENDMDL
MODEL        2
ATOM      1  N   ALA A   1       0.100   0.050   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.558   0.050   0.100  1.00 20.00           C
ATOM      3  C   ALA A   1       2.109   1.520   0.100  1.00 20.00           C
ATOM      4  O   ALA A   1       1.351   2.490   0.100  1.00 20.00           O
ATOM      5  N   GLY A   2       3.420   1.620   0.200  1.00 20.00           N
ATOM      6  CA  GLY A   2       4.180   2.950   0.200  1.00 20.00           C
ATOM      7  C   GLY A   2       5.690   2.850   0.300  1.00 20.00           C
ATOM      8  O   GLY A   2       6.250   1.710   0.300  1.00 20.00           O
ENDMDL
MODEL        3
ATOM      1  N   ALA A   1       0.200   0.100   0.100  1.00 20.00           N
ATOM      2  CA  ALA A   1       1.658   0.100   0.200  1.00 20.00           C
ATOM      3  C   ALA A   1       2.209   1.620   0.200  1.00 20.00           C
ATOM      4  O   ALA A   1       1.451   2.590   0.200  1.00 20.00           O
ATOM      5  N   GLY A   2       3.520   1.720   0.400  1.00 20.00           N
ATOM      6  CA  GLY A   2       4.380   3.100   0.400  1.00 20.00           C
ATOM      7  C   GLY A   2       5.890   3.000   0.500  1.00 20.00           C
ATOM      8  O   GLY A   2       6.450   1.810   0.500  1.00 20.00           O
ENDMDL
END
"""


def test_mmcif_writer_large_serial_and_multichar_chain():
    """format_mmcif preserves >99,999 serials and multi-character chain IDs without overflow."""
    assert yio.format_mmcif is format_mmcif
    assert ystruct.format_mmcif is format_mmcif

    atoms = [
        {
            "serial": 100001,
            "name": "CA",
            "res_name": "ALA",
            "chain": "AA",
            "resi": 10001,
            "icode": "",
            "x": 12.345,
            "y": -4.567,
            "z": 8.901,
            "bfactor": 35.5,
            "elem": "C",
            "is_het": False,
            "model": 1,
        },
        {
            "serial": 150234,
            "name": "O1",
            "res_name": "LIG",
            "chain": "CHAIN1",
            "resi": 99999,
            "icode": "",
            "x": 1.0,
            "y": 2.0,
            "z": 3.0,
            "bfactor": 12.0,
            "elem": "O",
            "is_het": True,
            "model": 1,
        },
    ]
    cif_text = format_mmcif(atoms, entry_id="BIG_COMPLEX")
    assert "100001" in cif_text
    assert "150234" in cif_text
    assert "CHAIN1" in cif_text
    assert "AA" in cif_text

    parsed, report = parse_mmcif_text(cif_text)
    assert len(parsed) == 2
    assert parsed[0]["serial"] == 100001
    assert parsed[0]["chain"] == "AA"
    assert parsed[1]["serial"] == 150234
    assert parsed[1]["chain"] == "CHAIN1"
    assert report.structure_id == "BIG_COMPLEX"


def test_sdf_writer_v2000_and_v3000():
    """format_sdf produces valid V2000 and V3000 SDF text."""
    assert yio.format_sdf is format_sdf
    assert ystruct.format_sdf is format_sdf

    atoms = [
        {"x": 0.0, "y": 0.0, "z": 0.0, "elem": "C"},
        {"x": 1.5, "y": 0.0, "z": 0.0, "elem": "O"},
    ]
    sdf_text = format_sdf(atoms, bonds=[(0, 1, 2)], title="CO_TEST")
    assert "CO_TEST" in sdf_text
    assert "V2000" in sdf_text
    assert "M  END" in sdf_text
    assert sdf_text.rstrip().endswith("$$$$")
    assert "  1  2  2" in sdf_text

    # >999 atoms triggers V3000
    many_atoms = [{"x": float(i), "y": 0.0, "z": 0.0, "elem": "C"} for i in range(1005)]
    sdf_v3 = format_sdf(many_atoms, bonds=[], title="BIG_MOL")
    assert "V3000" in sdf_v3
    assert "M  V30 COUNTS 1005 0" in sdf_v3
    assert sdf_v3.rstrip().endswith("$$$$")


def test_trajectory_analysis_dialog_qpainter(qapp, tmp_path):
    """TrajectoryAnalysisDialog computes RMSD/Rg/RMSF/pairwise and renders via QPainter."""
    traj = Trajectory.from_structure_text(MINI_MULTI_MODEL_PDB, label="mini")
    dlg = TrajectoryAnalysisDialog(traj, lang="en")
    dlg.show()
    qapp.processEvents()

    assert len(dlg.rmsd_values) == 3
    assert len(dlg.rg_values) == 3
    assert len(dlg.rmsf_values) == traj.n_atoms
    assert dlg.pairwise_matrix.shape == (3, 3)
    assert dlg.rmsd_values[0] == pytest.approx(0.0, abs=1e-5)

    # Render each pure-QPainter widget to QPixmap
    for widget in (dlg.plot_rmsd, dlg.plot_rg, dlg.plot_rmsf, dlg.plot_pairwise):
        pm = widget.grab()
        assert not pm.isNull()
        assert pm.width() > 0 and pm.height() > 0

    # Toggle align=False and verify recompute works
    dlg.chk_align.setChecked(False)
    qapp.processEvents()
    assert len(dlg.rmsd_values) == 3

    # Export CSV
    csv_path = tmp_path / "traj_metrics.csv"
    assert dlg.export_csv(str(csv_path)) is True
    assert csv_path.exists()
    assert "Frame,RMSD_A,Rg_A" in csv_path.read_text(encoding="utf-8")
    dlg.close()


def test_export_structure_and_animation_gif_and_mp4_warning(qapp, tmp_path):
    """ExportController saves PDB/mmCIF/SDF (full & selection), exports GIF, and warns on MP4 without ffmpeg."""
    v = ViewerWindow(lang="en")
    v.load_pdb_text(MINI_MULTI_MODEL_PDB, label="mini_traj")
    qapp.processEvents()

    with patch.object(QMessageBox, "information"), patch.object(QMessageBox, "warning") as mock_warn:
        # Full structure exports
        cif_p = tmp_path / "out.cif"
        pdb_p = tmp_path / "out.pdb"
        sdf_p = tmp_path / "out.sdf"
        assert v.export_structure(fmt="cif", selection_only=False, path=str(cif_p)) is True
        assert v.export_structure(fmt="pdb", selection_only=False, path=str(pdb_p)) is True
        assert v.export_structure(fmt="sdf", selection_only=False, path=str(sdf_p)) is True
        assert "_atom_site.group_PDB" in cif_p.read_text(encoding="utf-8")
        assert "ATOM" in pdb_p.read_text(encoding="utf-8")
        assert "$$$$" in sdf_p.read_text(encoding="utf-8")

        # Selection export
        v.selected_indices = {0, 1, 2}
        sel_sdf = tmp_path / "sel.sdf"
        assert v.export_structure(fmt="sdf", selection_only=True, path=str(sel_sdf)) is True
        assert "  3" in sel_sdf.read_text(encoding="utf-8")

        # GIF animation export using PIL.Image
        gif_p = tmp_path / "anim.gif"
        assert v.export_animation(path=str(gif_p), fps=10) is True
        assert gif_p.exists() and gif_p.stat().st_size > 0
        with Image.open(gif_p) as im:
            assert getattr(im, "n_frames", 1) == 3

        # MP4 without ffmpeg shows clean warning + GIF recommendation
        mp4_p = tmp_path / "anim.mp4"
        with patch.object(exp_mod, "_has_mp4_backend", return_value=False):
            assert v.export_animation(path=str(mp4_p), fps=10) is False
            assert mock_warn.called
            warn_text = mock_warn.call_args[0][2]
            assert "GIF" in warn_text

    v.close()


def test_structure_report_exports_html_csv_pdf(qapp, tmp_path):
    """StructureReportBuilder exports HTML, CSV, and Qt-native QPrinter PDF."""
    v = ViewerWindow(lang="en")
    v.load_pdb_text(MINI_MULTI_MODEL_PDB, label="report_test")
    qapp.processEvents()

    html_content = v.build_structure_report_html()
    html_p = tmp_path / "report.html"
    csv_p = tmp_path / "report.csv"
    pdf_p = tmp_path / "report.pdf"

    assert v.report_builder.export_report_html(html_content, path=str(html_p)) is True
    assert v.report_builder.export_report_csv(path=str(csv_p)) is True
    assert v.report_builder.export_report_pdf(html_content, path=str(pdf_p)) is True

    assert "<!DOCTYPE html>" in html_p.read_text(encoding="utf-8")
    assert "Total Atoms" in csv_p.read_text(encoding="utf-8")
    assert pdf_p.exists() and pdf_p.read_bytes().startswith(b"%PDF-")
    v.close()


def test_blast_window_tsv_export_and_open_in_3d(qapp, tmp_path):
    """BlastWindow exports TSV and launches ViewerWindow.fetch_pdb for extracted PDB ID."""
    assert extract_pdb_id("pdb|1CRN|A Crambin") == "1CRN"
    assert extract_pdb_id("Hit: 4HHB_A Hemoglobin") == "4HHB"
    tsv = format_blast_tsv("pdb|1CRN|A Crambin\nScore = 95 bits")
    assert "1CRN" in tsv

    bw = BlastWindow(home_window=None, lang="en")
    bw.on_blast_finished("pdb|1CRN|A Crambin\nScore = 95 bits")
    assert bw.btn_export_tsv.isEnabled()
    assert bw.btn_open_3d.isEnabled()

    tsv_p = tmp_path / "blast.tsv"
    assert bw.export_tsv(path=str(tsv_p)) is True
    assert "1CRN" in tsv_p.read_text(encoding="utf-8")

    fake_viewer = MagicMock()
    opened_id = bw.open_selected_in_viewer(viewer=fake_viewer)
    assert opened_id == "1CRN"
    fake_viewer.fetch_pdb.assert_called_once_with("1CRN")
    bw.close()

    # HomeWindow.open_viewer() assigns self.viewer; ensure no duplicate ViewerWindow is spawned
    class _FakeHome:
        def __init__(self):
            self.viewer = None

        def open_viewer(self):
            if self.viewer is None:
                self.viewer = MagicMock()

    fake_home = _FakeHome()
    bw_home = BlastWindow(home_window=fake_home, lang="en")
    bw_home.on_blast_finished("pdb|1CRN|A Crambin\nScore = 95 bits")
    opened_home_id = bw_home.open_selected_in_viewer()
    assert opened_home_id == "1CRN"
    assert not hasattr(bw_home, "_launched_viewer")
    fake_home.viewer.fetch_pdb.assert_called_once_with("1CRN")
    bw_home.close()


def test_3d_controls_and_zero_actor_leaks(qapp):
    """Opacity, Z-clipping, Ortho camera, and 3D ruler labels cause zero VTK actor leaks across rebuild/frame updates."""
    v = ViewerWindow(lang="en")
    v.load_pdb_text(MINI_MULTI_MODEL_PDB, label="leak_check")
    qapp.processEvents()

    # 1. Opacity
    v.slider_opacity.setValue(50)
    assert v.main_mesh_actor.GetProperty().GetOpacity() == pytest.approx(0.5, abs=0.02)

    # 2. Orthographic / Perspective toggle
    v.chk_ortho.setChecked(True)
    assert bool(v.plotter.camera.parallel_projection) is True
    v.chk_ortho.setChecked(False)
    assert bool(v.plotter.camera.parallel_projection) is False

    # 3. Z-Clipping
    v.slider_clip_near.setValue(20)
    v.slider_clip_far.setValue(80)
    assert len(v._clipping_planes) == 2

    # 4. Ruler 3D labels
    v.set_ruler_atoms([0, 1])
    assert len(v.ruler_actors) >= 2

    # Actor count must remain strictly constant across repeated rebuild_scene and _apply_frame_points
    baseline_actors = len(v.plotter.renderer.actors)
    for _ in range(3):
        v.rebuild_scene(async_build=False)
        assert len(v.plotter.renderer.actors) == baseline_actors
        assert len(v._clipping_planes) == 2

    for frame_idx in (1, 2, 0, 2, 1):
        v._apply_frame_points(frame_idx)
        assert len(v.plotter.renderer.actors) == baseline_actors
        assert len(v._clipping_planes) == 2

    # Clearing Z-clipping removes clipping planes
    v.slider_clip_near.setValue(0)
    v.slider_clip_far.setValue(100)
    assert len(v._clipping_planes) == 0

    v.close()
