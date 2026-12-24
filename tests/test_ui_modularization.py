"""MV-4 Regression Tests: yoda_ui Modularization, 4-Tab Sidebar, 3D Click Modes, and Packaging."""
from __future__ import annotations

import pkgutil
import tomllib
from pathlib import Path

import numpy as np
import pytest

import app
from tests.helpers import atom_line, ca_pdb, helix_ca

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def test_four_tab_sidebar_and_i18n_and_controller_wiring(qapp):
    """Verify ViewerWindow exposes a 4-tab sidebar (EN/TR) with all 6 controllers and legacy attributes."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        assert v.sidebar_tabs.count() == 4

        # Check EN tab titles
        v.set_language("en")
        en_titles = [v.sidebar_tabs.tabText(i) for i in range(4)]
        assert "Render" in en_titles[0]
        assert "Selection" in en_titles[1]
        assert "Analysis" in en_titles[2]
        assert "Docking" in en_titles[3]

        # Check TR tab titles
        v.set_language("tr")
        tr_titles = [v.sidebar_tabs.tabText(i) for i in range(4)]
        assert "Görünüm" in tr_titles[0]
        assert "Seçim" in tr_titles[1]
        assert "Analiz" in tr_titles[2]
        assert "Docking" in tr_titles[3]

        # Verify all 6 controllers are attached
        assert isinstance(v.scene_controller, app.SceneController)
        assert isinstance(v.docking_controller, app.DockingController)
        assert isinstance(v.ruler_controller, app.RulerController)
        assert isinstance(v.trajectory_controller, app.TrajectoryController)
        assert isinstance(v.report_builder, app.StructureReportBuilder)
        assert isinstance(v.export_controller, app.ExportController)

        # Verify key legacy widget attributes are preserved verbatim
        for attr in (
            "combo_rep", "combo_color", "combo_shader", "slider_thick", "txt_pdb",
            "lbl_docking_status", "spin_model", "player_bar", "seq_inspector",
            "chk_interactions", "combo_ruler_mode", "spin_ruler_a1", "spin_ruler_a2",
            "spin_ruler_a3", "spin_ruler_a4",
        ):
            assert hasattr(v, attr), f"Missing preserved attribute: {attr}"
    finally:
        v.close()
        hw.close()


def test_explicit_3d_click_modes_isolate_inspect_select_and_measure(qapp):
    """Verify Inspect / Select / Measure modes are mutually exclusive and never clobber each other."""
    hw = app.HomeWindow()
    hw.open_viewer()
    v = hw.viewer
    try:
        pdb_txt = "\n".join([
            atom_line(1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, elem="C"),
            atom_line(2, "CA", "GLY", "A", 2, 3.8, 0.0, 0.0, elem="C"),
            atom_line(3, "CA", "VAL", "A", 3, 7.6, 0.0, 0.0, elem="C"),
        ]) + "\n"
        v.load_pdb_text(pdb_txt, "3MODE")

        # i18n check for mode buttons
        v.set_language("en")
        assert "Inspect" in v.btn_mode_inspect.text()
        assert "Select" in v.btn_mode_select.text()
        assert "Measure" in v.btn_mode_measure.text()
        v.set_language("tr")
        assert "İncele" in v.btn_mode_inspect.text()
        assert "Seç" in v.btn_mode_select.text()
        assert "Ölç" in v.btn_mode_measure.text()

        pt0 = np.array([0.0, 0.0, 0.0]) - v.current_centroid
        pt1 = np.array([3.8, 0.0, 0.0]) - v.current_centroid
        pt2 = np.array([7.6, 0.0, 0.0]) - v.current_centroid

        # 1. Inspect mode: highlights & focuses sequence inspector, touches NEITHER selection NOR ruler
        v.set_click_mode("inspect")
        assert v.click_mode == "inspect" and v.btn_mode_inspect.isChecked()
        v.on_scene_point_picked(pt0)
        assert v.highlight_actor is not None
        assert v.selected_indices == set()
        assert v.ruler_selected_atoms == []

        # 2. Select mode: selects residue 2, does NOT add to ruler
        v.set_click_mode("select")
        assert v.click_mode == "select" and v.btn_mode_select.isChecked()
        v.on_scene_point_picked(pt1)
        assert v.selected_indices == {1}
        assert v.ruler_selected_atoms == []

        # 3. Measure mode: adds atom 2 to ruler, does NOT overwrite existing selection {1}
        v.set_click_mode("measure")
        assert v.click_mode == "measure" and v.btn_mode_measure.isChecked()
        v.on_scene_point_picked(pt2)
        assert v.ruler_selected_atoms == [2]
        assert v.selected_indices == {1}

        with pytest.raises(ValueError):
            v.set_click_mode("invalid_mode")
    finally:
        v.close()
        hw.close()


def test_yoda_ui_package_discovery_facade_and_packaging():
    """Verify yoda_ui submodules, app.py facade re-exports, spec collect_submodules, and pyproject.toml."""
    import yoda_ui

    discovered = {
        mod.name
        for mod in pkgutil.walk_packages(yoda_ui.__path__, prefix="yoda_ui.")
    }
    expected = {
        "yoda_ui.i18n",
        "yoda_ui.theme",
        "yoda_ui.workers",
        "yoda_ui.widgets",
        "yoda_ui.widgets.sequence_inspector",
        "yoda_ui.widgets.trajectory_player",
        "yoda_ui.dialogs",
        "yoda_ui.dialogs.ligand_diagram",
        "yoda_ui.dialogs.smiles_input",
        "yoda_ui.dialogs.morph_dialog",
        "yoda_ui.windows",
        "yoda_ui.windows.base",
        "yoda_ui.windows.home",
        "yoda_ui.windows.msa",
        "yoda_ui.windows.blast",
        "yoda_ui.windows.alignment",
        "yoda_ui.windows.structural_alignment",
        "yoda_ui.windows.viewer",
        "yoda_ui.viewer",
        "yoda_ui.viewer.scene_controller",
        "yoda_ui.viewer.docking_controller",
        "yoda_ui.viewer.ruler_controller",
        "yoda_ui.viewer.trajectory_controller",
        "yoda_ui.viewer.report_builder",
        "yoda_ui.viewer.export_controller",
    }
    assert expected.issubset(discovered)

    # Required facade re-exports on app.py
    for sym in (
        "HomeWindow", "ViewerWindow", "MSAWindow", "BlastWindow",
        "AlignmentWindow", "StructuralAlignmentWindow",
        "MorphDialog", "SmilesInputDialog", "LigandDiagramDialog",
        "FetchWorker", "BlastWorker", "ComputeWorker", "CancelToken",
        "TrajectoryVTKCache", "QTextBrowser",
        "build_mesh", "detect_non_covalent_interactions", "compute_sasa",
    ):
        assert hasattr(app, sym), f"app.py facade missing symbol: {sym}"

    # Verify spec and pyproject.toml include yoda_ui
    spec_text = (PROJECT_ROOT / "yoda_studio.spec").read_text(encoding="utf-8")
    assert "collect_submodules('yoda_ui')" in spec_text

    data = tomllib.loads((PROJECT_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    includes = data["tool"]["setuptools"]["packages"]["find"]["include"]
    assert "yoda_core*" in includes and "yoda_ui*" in includes
