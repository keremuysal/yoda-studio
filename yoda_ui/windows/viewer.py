"""3D Molecule Viewer window (ViewerWindow) with 4-tab sidebar, 3D click modes, and controller delegation."""
from __future__ import annotations

import os
from collections import OrderedDict

import numpy as np
from pyvistaqt import QtInteractor
from PySide6.QtCore import QEvent, QObject, QThreadPool, QTimer, Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QButtonGroup, QCheckBox, QComboBox, QDialog,
    QDoubleSpinBox, QFileDialog, QGroupBox, QHBoxLayout, QHeaderView, QLabel,
    QLineEdit, QMessageBox, QProgressBar, QPushButton, QScrollArea, QSlider,
    QSpinBox, QSplitter, QTableWidget, QTabWidget, QTextEdit, QVBoxLayout, QWidget,
)

from yoda_core.docking_io import DockingPose
from yoda_core.morphing import MorphResult
from yoda_core.sasa import compute_sasa as _core_compute_sasa
from yoda_core.selection import SelectionEngine, SelectionError
from yoda_core.structure import (
    PDBParser,
    detect_non_covalent_interactions as _core_detect_interactions,
    parse_structure_text,
)
from yoda_core.trajectory import Trajectory
from ..dialogs.ligand_diagram import LigandDiagramDialog
from ..dialogs.morph_dialog import MorphDialog
from ..dialogs.smiles_input import SmilesInputDialog
from ..dialogs.trajectory_analysis import TrajectoryAnalysisDialog
from ..i18n import TRANSLATIONS
from ..viewer import (
    DockingController,
    ExportController,
    RulerController,
    SceneController,
    StructureReportBuilder,
    TrajectoryController,
)
from ..viewer._compat import resolve_app_attr
from ..widgets.sequence_inspector import SequenceInspectorWidget
from ..widgets.trajectory_player import TrajectoryPlayerBar
from ..workers import (
    CancelToken,
    ComputeWorker,
    FetchWorker,
    TrajectoryVTKCache,
    _structure_cache_key,
)
from .base import BaseAppWindow


class ViewerWindow(BaseAppWindow):
    SUPPORTED_DROP_EXTS = ('.pdb', '.cif', '.mmcif', '.ent', '.pdbqt')
    CLICK_MODES = ('inspect', 'select', 'measure')

    def setup_menus(self):
        super().setup_menus()
        self.act_open = QAction(self)
        self.act_open.setShortcut(QKeySequence.Open)
        self.act_open.triggered.connect(self.open_file_dialog)
        self.menu_file.insertAction(self.act_home, self.act_open)
        self.act_smiles = QAction(self)
        self.act_smiles.triggered.connect(self.open_smiles_dialog)
        self.menu_file.insertAction(self.act_exit, self.act_smiles)
        self.act_morph = QAction(self)
        self.act_morph.triggered.connect(self.open_morph_dialog)
        self.menu_file.insertAction(self.act_exit, self.act_morph)

    def __init__(self, home_window=None, lang='tr'):
        super().__init__(home_window, lang)
        self.setAcceptDrops(True)
        self.atoms, self.bonds = [], []
        self.current_mesh_result, self.current_mesh, self.last_load_info = None, None, None
        self.is_dark_bg = True
        self.export_scale = 2
        self.raw_structure_text = ""
        self.n_models = 1
        self.main_mesh_actor = None
        self.silhouette_actor = None
        self.highlight_actor = None
        self.fetch_worker = None
        self._in_preset = False

        # Explicit 3D Click Mode ('inspect' | 'select' | 'measure')
        self.click_mode: str = 'select'

        # Selection state
        self.selected_indices = set()
        self.selection_actor = None
        self.current_selection_string = ""
        self.current_centroid = np.array([0.0, 0.0, 0.0])

        # Non-covalent interactions & Ruler state
        self.last_parse_report = None
        self.interactions_actor = None
        self.interactions_actors = []
        self.ruler_actors = []
        self.ruler_label_actors = []
        self.ruler_selected_atoms = []
        self._clipping_planes = []

        # Molecular Docking Pose Viewer state
        self.docking_poses: list[DockingPose] = []
        self.docking_pose_colors: list[tuple[float, float, float]] = []
        self.docking_filename = ""
        self.docking_source_label = ""
        self.docking_pose_actors = []
        self.docking_hbond_actors = []
        self.docking_last_contacts = {'pocket_atom_indices': set(), 'pocket_residues': [], 'hbonds': []}
        self._updating_docking_table = False

        self.rot_timer = QTimer(self)
        self.rot_timer.timeout.connect(self.do_autorotate)

        # Trajectory & NMR Ensemble Player state
        self.trajectory: Trajectory | None = None
        self.current_frame = 0
        self._trajectory_vtk_cache = TrajectoryVTKCache()
        self.traj_timer = QTimer(self)
        self.traj_timer.timeout.connect(self._on_traj_timer_tick)

        # Async compute infrastructure (QThreadPool + generation counters + structure caches)
        self.thread_pool = QThreadPool(self)
        self._scene_gen = 0
        self._load_gen = 0
        self._report_gen = 0
        self._interactions_gen = 0
        self._docking_gen = 0
        self._active_tokens: dict[str, CancelToken] = {}
        self._inflight_signals: set[QObject] = set()
        self._highlight_atom_idx: int | None = None
        self._interactions_cache: OrderedDict[str, dict] = OrderedDict()
        self._sasa_cache: OrderedDict[str, dict] = OrderedDict()
        self._cache_max_entries = 8

        self.rebuild_timer = QTimer(self)
        self.rebuild_timer.setSingleShot(True)
        self.rebuild_timer.setInterval(120)
        self.rebuild_timer.timeout.connect(self._on_debounced_rebuild)

        # Responsibility-focused controllers
        self.scene_controller = SceneController(self)
        self.docking_controller = DockingController(self)
        self.ruler_controller = RulerController(self)
        self.trajectory_controller = TrajectoryController(self)
        self.report_builder = StructureReportBuilder(self)
        self.export_controller = ExportController(self)

        self.setup_ui()
        self.update_language()

    # ------------------------------------------------------------------
    # Async generation, cancel & caching helpers
    # ------------------------------------------------------------------
    def _next_generation(self, kind: str) -> tuple[int, CancelToken]:
        prev = self._active_tokens.pop(kind, None)
        if prev is not None:
            prev.cancel()
        attr = f'_{kind}_gen'
        new_gen = getattr(self, attr, 0) + 1
        setattr(self, attr, new_gen)
        token = CancelToken(new_gen)
        self._active_tokens[kind] = token
        return new_gen, token

    def _finish_task_token(self, kind: str, generation: int) -> None:
        tok = self._active_tokens.get(kind)
        if tok is not None and tok.generation == generation:
            self._active_tokens.pop(kind, None)
        if not self._active_tokens:
            self._set_busy_ui("")

    def _set_busy_ui(self, message: str = "") -> None:
        busy = bool(message)
        if hasattr(self, 'lbl_async_status'):
            self.lbl_async_status.setText(message)
        if hasattr(self, 'progress_bar'):
            self.progress_bar.setVisible(busy)
        if hasattr(self, 'btn_cancel_task'):
            self.btn_cancel_task.setVisible(busy)

    def cancel_active_tasks(self) -> None:
        for kind, tok in list(self._active_tokens.items()):
            tok.cancel()
            attr = f'_{kind}_gen'
            setattr(self, attr, getattr(self, attr, 0) + 1)
        self._active_tokens.clear()
        self._set_busy_ui("")

    def _on_debounced_rebuild(self):
        self.rebuild_scene(async_build=True)

    def get_cached_interactions(self, atoms=None) -> dict:
        target = self.atoms if atoms is None else atoms
        key = _structure_cache_key(target)
        if key in self._interactions_cache:
            self._interactions_cache.move_to_end(key)
            return self._interactions_cache[key]
        detect_fn = resolve_app_attr("detect_non_covalent_interactions", _core_detect_interactions)
        res = detect_fn(target)
        self._interactions_cache[key] = res
        while len(self._interactions_cache) > self._cache_max_entries:
            self._interactions_cache.popitem(last=False)
        return res

    def get_cached_sasa(self, atoms=None) -> dict:
        target = self.atoms if atoms is None else atoms
        key = _structure_cache_key(target)
        if key in self._sasa_cache:
            self._sasa_cache.move_to_end(key)
            return self._sasa_cache[key]
        sasa_fn = resolve_app_attr("compute_sasa", _core_compute_sasa)
        res = sasa_fn(target)
        self._sasa_cache[key] = res
        while len(self._sasa_cache) > self._cache_max_entries:
            self._sasa_cache.popitem(last=False)
        return res

    def closeEvent(self, event):
        self.cancel_active_tasks()
        if hasattr(self, 'traj_timer') and self.traj_timer.isActive():
            self.traj_timer.stop()
        if hasattr(self, 'rot_timer'):
            self.rot_timer.stop()
        if hasattr(self, 'rebuild_timer'):
            self.rebuild_timer.stop()
        if self.fetch_worker is not None and self.fetch_worker.isRunning():
            self.fetch_worker.cancel()
            self.fetch_worker.wait(1000)
        if hasattr(self, 'thread_pool') and self.thread_pool is not None:
            self.thread_pool.clear()
            self.thread_pool.waitForDone(5000)
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        if hasattr(self, '_interactions_cache'):
            self._interactions_cache.clear()
        if hasattr(self, '_sasa_cache'):
            self._sasa_cache.clear()
        if hasattr(self, 'plotter'):
            try:
                self.plotter.close()
            except Exception:
                pass
        super().closeEvent(event)

    # ------------------------------------------------------------------
    # UI Construction (4-Tab Sidebar + 3D Click Mode Bar + Viewport)
    # ------------------------------------------------------------------
    def _make_scroll_tab(self) -> tuple[QScrollArea, QVBoxLayout]:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        inner = QWidget()
        lay = QVBoxLayout(inner)
        lay.setSpacing(12)
        lay.setContentsMargins(8, 8, 8, 8)
        scroll.setWidget(inner)
        return scroll, lay

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)

        splitter = QSplitter(Qt.Horizontal)
        main_layout.addWidget(splitter)

        # 4-Tab Sidebar (QTabWidget)
        self.sidebar_tabs = QTabWidget()
        self.sidebar_tabs.setMinimumWidth(400)

        # ---- Tab 0: Render (Görünüm) ----
        self.tab_render, lay_tab_render = self._make_scroll_tab()

        self.grp_overview = QGroupBox()
        lay_ov = QVBoxLayout(self.grp_overview)
        self.lbl_overview_title = QLabel()
        self.lbl_overview_title.setObjectName('overviewTitle')
        lay_ov.addWidget(self.lbl_overview_title)
        self.lbl_overview_subtitle = QLabel()
        self.lbl_overview_subtitle.setObjectName('overviewSubtitle')
        self.lbl_overview_subtitle.setWordWrap(True)
        lay_ov.addWidget(self.lbl_overview_subtitle)
        self.lbl_overview_source = QLabel()
        lay_ov.addWidget(self.lbl_overview_source)
        self.lbl_overview_structure = QLabel()
        lay_ov.addWidget(self.lbl_overview_structure)
        self.lbl_overview_meta = QLabel()
        self.lbl_overview_meta.setWordWrap(True)
        self.lbl_overview_meta.setStyleSheet("color: #a7b5c9; font-size: 11px;")
        lay_ov.addWidget(self.lbl_overview_meta)
        self.lbl_overview_render = QLabel()
        self.lbl_overview_render.setWordWrap(True)
        lay_ov.addWidget(self.lbl_overview_render)
        self.lbl_overview_mesh = QLabel()
        lay_ov.addWidget(self.lbl_overview_mesh)
        lay_tab_render.addWidget(self.grp_overview)

        self.grp_load = QGroupBox()
        lay_load = QVBoxLayout(self.grp_load)
        row_pdb = QHBoxLayout()
        self.txt_pdb = QLineEdit()
        self.btn_fetch = QPushButton()
        self.txt_pdb.returnPressed.connect(self.fetch_pdb)
        self.btn_fetch.clicked.connect(self.fetch_pdb)
        row_pdb.addWidget(self.txt_pdb)
        row_pdb.addWidget(self.btn_fetch)
        lay_load.addLayout(row_pdb)
        self.btn_file = QPushButton()
        self.btn_file.clicked.connect(self.open_file_dialog)
        lay_load.addWidget(self.btn_file)

        row_model = QHBoxLayout()
        self.lbl_model = QLabel()
        self.spin_model = QSpinBox()
        self.spin_model.setRange(1, 1)
        self.spin_model.setEnabled(False)
        self.spin_model.valueChanged.connect(self.on_model_changed)
        row_model.addWidget(self.lbl_model)
        row_model.addWidget(self.spin_model)
        row_model.addStretch()
        lay_load.addLayout(row_model)

        self.lbl_status = QLabel()
        self.lbl_status.setStyleSheet("color: #8992a0; font-size: 11px;")
        self.lbl_status.setWordWrap(True)
        lay_load.addWidget(self.lbl_status)
        lay_tab_render.addWidget(self.grp_load)

        self.grp_presets = QGroupBox()
        lay_pre = QVBoxLayout(self.grp_presets)
        row_p1, row_p2 = QHBoxLayout(), QHBoxLayout()
        self.btn_pre_pub = QPushButton()
        self.btn_pre_print = QPushButton()
        self.btn_pre_stick = QPushButton()
        self.btn_pre_vdw = QPushButton()
        self.btn_pre_pub.clicked.connect(lambda: self.apply_preset_publication(async_build=True))
        self.btn_pre_print.clicked.connect(lambda: self.apply_preset_print(async_build=True))
        self.btn_pre_stick.clicked.connect(lambda: self.apply_preset_stick(async_build=True))
        self.btn_pre_vdw.clicked.connect(lambda: self.apply_preset_vdw(async_build=True))
        row_p1.addWidget(self.btn_pre_pub)
        row_p1.addWidget(self.btn_pre_print)
        row_p2.addWidget(self.btn_pre_stick)
        row_p2.addWidget(self.btn_pre_vdw)
        lay_pre.addLayout(row_p1)
        lay_pre.addLayout(row_p2)
        lay_tab_render.addWidget(self.grp_presets)

        self.grp_rep = QGroupBox()
        lay_rep = QVBoxLayout(self.grp_rep)
        self.lbl_rep_title = QLabel()
        self.combo_rep = QComboBox()
        self.combo_rep.currentIndexChanged.connect(self._on_control_rebuild)
        lay_rep.addWidget(self.lbl_rep_title)
        lay_rep.addWidget(self.combo_rep)
        self.lbl_color_title = QLabel()
        self.combo_color = QComboBox()
        self.combo_color.currentIndexChanged.connect(self._on_control_rebuild)
        lay_rep.addWidget(self.lbl_color_title)
        lay_rep.addWidget(self.combo_color)
        self.lbl_shader_title = QLabel()
        self.combo_shader = QComboBox()
        self.combo_shader.currentIndexChanged.connect(self._on_control_rebuild)
        lay_rep.addWidget(self.lbl_shader_title)
        lay_rep.addWidget(self.combo_shader)
        lay_tab_render.addWidget(self.grp_rep)

        self.grp_settings = QGroupBox()
        lay_settings = QVBoxLayout(self.grp_settings)

        def add_slider(lbl_widget, spin_w, sld_w, min_v, max_v, val, is_float=False):
            r = QHBoxLayout()
            spin_w.setRange(min_v if not is_float else min_v / 100.0, max_v if not is_float else max_v / 100.0)
            if is_float:
                spin_w.setSingleStep(0.05)
                spin_w.setDecimals(2)
            spin_w.setKeyboardTracking(False)
            r.addWidget(lbl_widget)
            r.addWidget(spin_w)
            r.addStretch()
            lay_settings.addLayout(r)
            sld_w.setRange(min_v, max_v)
            sld_w.setValue(val)
            spin_w.setValue(val if not is_float else val / 100.0)

            def on_sld(v):
                spin_w.blockSignals(True)
                spin_w.setValue(v / 100.0 if is_float else v)
                spin_w.blockSignals(False)
                self.on_param_change()

            def on_spin(v):
                sld_w.blockSignals(True)
                sld_w.setValue(int(round(v * 100.0)) if is_float else int(v))
                sld_w.blockSignals(False)
                self.on_param_change()

            sld_w.valueChanged.connect(on_sld)
            spin_w.valueChanged.connect(on_spin)
            lay_settings.addWidget(sld_w)

        self.lbl_thick = QLabel()
        self.spin_thick, self.slider_thick = QDoubleSpinBox(), QSlider(Qt.Horizontal)
        self.spin_thick.setSuffix("x")
        add_slider(self.lbl_thick, self.spin_thick, self.slider_thick, 30, 220, 100, True)

        self.lbl_sat = QLabel()
        self.spin_sat, self.slider_sat = QSpinBox(), QSlider(Qt.Horizontal)
        self.spin_sat.setSuffix("%")
        add_slider(self.lbl_sat, self.spin_sat, self.slider_sat, 0, 200, 100)

        self.lbl_smooth = QLabel()
        self.spin_smooth, self.slider_smooth = QSpinBox(), QSlider(Qt.Horizontal)
        add_slider(self.lbl_smooth, self.spin_smooth, self.slider_smooth, 0, 40, 6)

        self.lbl_opacity = QLabel()
        self.slider_opacity = QSlider(Qt.Horizontal)
        self.slider_opacity.setRange(10, 100)
        self.slider_opacity.setValue(100)
        self.slider_opacity.valueChanged.connect(self.on_opacity_changed)
        lay_settings.addWidget(self.lbl_opacity)
        lay_settings.addWidget(self.slider_opacity)

        self.lbl_clip_near = QLabel()
        self.slider_clip_near = QSlider(Qt.Horizontal)
        self.slider_clip_near.setRange(0, 95)
        self.slider_clip_near.setValue(0)
        self.slider_clip_near.valueChanged.connect(self.on_clipping_changed)
        lay_settings.addWidget(self.lbl_clip_near)
        lay_settings.addWidget(self.slider_clip_near)

        self.lbl_clip_far = QLabel()
        self.slider_clip_far = QSlider(Qt.Horizontal)
        self.slider_clip_far.setRange(5, 100)
        self.slider_clip_far.setValue(100)
        self.slider_clip_far.valueChanged.connect(self.on_clipping_changed)
        lay_settings.addWidget(self.lbl_clip_far)
        lay_settings.addWidget(self.slider_clip_far)

        self.chk_ortho = QCheckBox()
        self.chk_ortho.stateChanged.connect(self.on_camera_projection_toggled)
        lay_settings.addWidget(self.chk_ortho)

        self.chk_autorotate = QCheckBox()
        self.chk_autorotate.stateChanged.connect(self.toggle_autorotate)
        lay_settings.addWidget(self.chk_autorotate)
        self.btn_bg_toggle = QPushButton()
        self.btn_bg_toggle.clicked.connect(self.toggle_background)
        lay_settings.addWidget(self.btn_bg_toggle)
        lay_tab_render.addWidget(self.grp_settings)

        self.grp_exp = QGroupBox()
        lay_exp = QVBoxLayout(self.grp_exp)
        row_exp = QHBoxLayout()
        self.btn_stl = QPushButton()
        self.btn_obj = QPushButton()
        self.btn_ply = QPushButton()
        self.btn_stl.clicked.connect(lambda: self.export_mesh('stl'))
        self.btn_obj.clicked.connect(lambda: self.export_mesh('obj'))
        self.btn_ply.clicked.connect(lambda: self.export_mesh('ply'))
        row_exp.addWidget(self.btn_stl)
        row_exp.addWidget(self.btn_obj)
        row_exp.addWidget(self.btn_ply)
        lay_exp.addLayout(row_exp)
        self.btn_ray_png = QPushButton()
        self.btn_ray_png.clicked.connect(self.export_image)
        lay_exp.addWidget(self.btn_ray_png)
        self.btn_export_struct = QPushButton()
        self.btn_export_struct.clicked.connect(lambda: self.export_structure(selection_only=False))
        lay_exp.addWidget(self.btn_export_struct)
        self.btn_export_sel = QPushButton()
        self.btn_export_sel.clicked.connect(lambda: self.export_structure(selection_only=True))
        lay_exp.addWidget(self.btn_export_sel)
        lay_tab_render.addWidget(self.grp_exp)
        lay_tab_render.addStretch()

        # ---- Tab 1: Selection & Sequence (Seçim & Dizi) ----
        self.tab_selection, lay_tab_sel = self._make_scroll_tab()

        self.grp_comp = QGroupBox()
        lay_comp = QVBoxLayout(self.grp_comp)
        self.chk_polymer = QCheckBox()
        self.chk_organic = QCheckBox()
        self.chk_inorganic = QCheckBox()
        self.chk_solvent = QCheckBox()
        for chk, state in zip(
            [self.chk_polymer, self.chk_organic, self.chk_inorganic, self.chk_solvent],
            [True, True, True, False],
        ):
            chk.setChecked(state)
            chk.stateChanged.connect(self._on_control_rebuild)
            lay_comp.addWidget(chk)
        lay_tab_sel.addWidget(self.grp_comp)

        self.grp_cmd = QGroupBox()
        lay_cmd = QVBoxLayout(self.grp_cmd)

        row_sel1 = QHBoxLayout()
        self.combo_sel_type = QComboBox()
        self.combo_sel_type.currentIndexChanged.connect(self.update_sel_values)
        self.combo_sel_val = QComboBox()
        self.combo_sel_val.setEditable(True)
        row_sel1.addWidget(self.combo_sel_type, 1)
        row_sel1.addWidget(self.combo_sel_val, 2)
        lay_cmd.addLayout(row_sel1)

        row_sel2 = QHBoxLayout()
        self.btn_sel_new = QPushButton()
        self.btn_sel_and = QPushButton()
        self.btn_sel_or = QPushButton()
        self.btn_sel_new.clicked.connect(lambda: self.build_and_execute_cmd("NEW"))
        self.btn_sel_and.clicked.connect(lambda: self.build_and_execute_cmd("AND"))
        self.btn_sel_or.clicked.connect(lambda: self.build_and_execute_cmd("OR"))
        row_sel2.addWidget(self.btn_sel_new)
        row_sel2.addWidget(self.btn_sel_and)
        row_sel2.addWidget(self.btn_sel_or)
        lay_cmd.addLayout(row_sel2)

        row_sel3 = QHBoxLayout()
        self.btn_sel_pocket = QPushButton()
        self.btn_sel_pocket.clicked.connect(self.select_binding_pocket)
        self.btn_sel_zoom = QPushButton()
        self.btn_sel_zoom.clicked.connect(self.zoom_to_selection)
        self.btn_sel_clear = QPushButton()
        self.btn_sel_clear.clicked.connect(self.clear_selection)
        row_sel3.addWidget(self.btn_sel_pocket)
        row_sel3.addWidget(self.btn_sel_zoom)
        row_sel3.addWidget(self.btn_sel_clear)
        lay_cmd.addLayout(row_sel3)

        self.lbl_cmd_log = QLabel()
        self.lbl_cmd_log.setStyleSheet("color: #f5a623; font-weight: bold;")
        self.lbl_cmd_log.setWordWrap(True)
        lay_cmd.addWidget(self.lbl_cmd_log)
        lay_tab_sel.addWidget(self.grp_cmd)
        lay_tab_sel.addStretch()

        # ---- Tab 2: Analysis & Interactions (Analiz & Etkileşim) ----
        self.tab_analysis, lay_tab_ana = self._make_scroll_tab()

        self.grp_interactions = QGroupBox()
        lay_inter = QVBoxLayout(self.grp_interactions)
        self.chk_interactions = QCheckBox()
        self.chk_interactions.setChecked(False)
        self.chk_interactions.stateChanged.connect(self.toggle_interactions)
        lay_inter.addWidget(self.chk_interactions)
        self.btn_struct_report = QPushButton()
        self.btn_struct_report.clicked.connect(lambda: self.show_structure_report(async_report=True))
        lay_inter.addWidget(self.btn_struct_report)
        self.btn_interaction_2d = QPushButton()
        self.btn_interaction_2d.clicked.connect(self.show_interaction_diagram)
        lay_inter.addWidget(self.btn_interaction_2d)
        lay_tab_ana.addWidget(self.grp_interactions)

        self.grp_ruler = QGroupBox()
        lay_ruler = QVBoxLayout(self.grp_ruler)

        row_rmode = QHBoxLayout()
        self.lbl_ruler_mode = QLabel()
        self.combo_ruler_mode = QComboBox()
        self.combo_ruler_mode.currentIndexChanged.connect(self.on_ruler_mode_changed)
        row_rmode.addWidget(self.lbl_ruler_mode)
        row_rmode.addWidget(self.combo_ruler_mode, 1)
        lay_ruler.addLayout(row_rmode)

        self.lbl_ruler_atom1 = QLabel()
        self.lbl_ruler_atom2 = QLabel()
        self.lbl_ruler_atom3 = QLabel()
        self.lbl_ruler_atom4 = QLabel()
        for albl in (self.lbl_ruler_atom1, self.lbl_ruler_atom2, self.lbl_ruler_atom3, self.lbl_ruler_atom4):
            albl.setStyleSheet("color: #cbd5e1; font-size: 11px;")
            lay_ruler.addWidget(albl)

        self.lbl_ruler_result = QLabel()
        self.lbl_ruler_result.setStyleSheet("color: #7ee787; font-weight: bold; font-size: 12px;")
        self.lbl_ruler_result.setWordWrap(True)
        lay_ruler.addWidget(self.lbl_ruler_result)

        row_rspins = QHBoxLayout()
        self.spin_ruler_a1 = QSpinBox()
        self.spin_ruler_a2 = QSpinBox()
        self.spin_ruler_a3 = QSpinBox()
        self.spin_ruler_a4 = QSpinBox()
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, 999999)
            row_rspins.addWidget(sp)
        lay_ruler.addLayout(row_rspins)

        row_rbtns = QHBoxLayout()
        self.btn_ruler_apply = QPushButton()
        self.btn_ruler_apply.clicked.connect(self.apply_ruler_spins)
        self.btn_ruler_clear = QPushButton()
        self.btn_ruler_clear.clicked.connect(self.clear_ruler)
        row_rbtns.addWidget(self.btn_ruler_apply)
        row_rbtns.addWidget(self.btn_ruler_clear)
        lay_ruler.addLayout(row_rbtns)
        lay_tab_ana.addWidget(self.grp_ruler)
        lay_tab_ana.addStretch()

        # ---- Tab 3: Docking & Trajectory (Docking & Yörünge) ----
        self.tab_docking, lay_tab_dock = self._make_scroll_tab()

        self.grp_docking = QGroupBox()
        lay_dock = QVBoxLayout(self.grp_docking)

        row_dock_btns = QHBoxLayout()
        self.btn_load_pdbqt = QPushButton()
        self.btn_load_pdbqt.clicked.connect(self.open_pdbqt_dialog)
        self.btn_docking_show_all = QPushButton()
        self.btn_docking_show_all.clicked.connect(self.check_all_docking_poses)
        self.btn_docking_clear = QPushButton()
        self.btn_docking_clear.clicked.connect(self.clear_docking_poses)
        row_dock_btns.addWidget(self.btn_load_pdbqt, 2)
        row_dock_btns.addWidget(self.btn_docking_show_all, 1)
        row_dock_btns.addWidget(self.btn_docking_clear, 1)
        lay_dock.addLayout(row_dock_btns)

        self.lbl_docking_status = QLabel()
        self.lbl_docking_status.setStyleSheet("color: #94a3b8; font-size: 11px;")
        self.lbl_docking_status.setWordWrap(True)
        lay_dock.addWidget(self.lbl_docking_status)

        self.tbl_docking = QTableWidget(0, 4)
        self.docking_table = self.tbl_docking
        self.table_docking = self.tbl_docking
        self.tbl_docking.setMinimumHeight(175)
        self.tbl_docking.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl_docking.setSelectionMode(QAbstractItemView.SingleSelection)
        self.tbl_docking.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl_docking.verticalHeader().setVisible(False)
        self.tbl_docking.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.tbl_docking.itemChanged.connect(self.on_docking_item_changed)
        self.tbl_docking.itemSelectionChanged.connect(self.on_docking_selection_changed)
        self.tbl_docking.cellClicked.connect(self.on_docking_cell_clicked)
        lay_dock.addWidget(self.tbl_docking)

        self.lbl_docking_contacts = QLabel()
        self.lbl_docking_contacts.setStyleSheet("color: #4ade80; font-weight: bold; font-size: 11px;")
        self.lbl_docking_contacts.setWordWrap(True)
        lay_dock.addWidget(self.lbl_docking_contacts)
        lay_tab_dock.addWidget(self.grp_docking)
        lay_tab_dock.addStretch()

        self.sidebar_tabs.addTab(self.tab_render, "")
        self.sidebar_tabs.addTab(self.tab_selection, "")
        self.sidebar_tabs.addTab(self.tab_analysis, "")
        self.sidebar_tabs.addTab(self.tab_docking, "")
        splitter.addWidget(self.sidebar_tabs)

        # ---- Right Panel: 3D Click Mode Toolbar + Plotter + Trajectory Bar + Sequence Inspector ----
        right_panel = QWidget(central)
        right_layout = QVBoxLayout(right_panel)
        right_layout.setContentsMargins(0, 0, 0, 0)
        right_layout.setSpacing(0)

        self.click_mode_bar = QWidget(right_panel)
        self.click_mode_bar.setStyleSheet(
            "background-color: #0d1524; border-bottom: 1px solid #253246;"
        )
        mode_lay = QHBoxLayout(self.click_mode_bar)
        mode_lay.setContentsMargins(10, 4, 10, 4)
        mode_lay.setSpacing(6)
        self.lbl_click_mode = QLabel()
        self.lbl_click_mode.setStyleSheet("color: #94a3b8; font-weight: 700; font-size: 12px; border: none;")
        mode_lay.addWidget(self.lbl_click_mode)

        mode_btn_css = (
            "QPushButton { padding: 4px 12px; font-size: 12px; border-radius: 6px; }"
            "QPushButton:checked { background-color: #0284c7; border-color: #38bdf8; color: #ffffff; }"
        )
        self.btn_mode_inspect = QPushButton()
        self.btn_mode_select = QPushButton()
        self.btn_mode_measure = QPushButton()
        self.click_mode_group = QButtonGroup(self)
        self.click_mode_group.setExclusive(True)
        for btn, mode_name in (
            (self.btn_mode_inspect, 'inspect'),
            (self.btn_mode_select, 'select'),
            (self.btn_mode_measure, 'measure'),
        ):
            btn.setCheckable(True)
            btn.setStyleSheet(mode_btn_css)
            btn.clicked.connect(lambda _checked=False, m=mode_name: self.set_click_mode(m))
            self.click_mode_group.addButton(btn)
            mode_lay.addWidget(btn)
        self.btn_mode_select.setChecked(True)
        mode_lay.addStretch()
        right_layout.addWidget(self.click_mode_bar, 0)

        self.plotter = QtInteractor(right_panel)
        self.plotter.set_background("#0a0c10")
        self.configure_3d_shading()
        try:
            self.plotter.enable_point_picking(
                callback=self.on_scene_point_picked,
                show_message=False,
                show_point=False,
            )
        except Exception:
            pass
        right_layout.addWidget(self.plotter.interactor, 1)
        self.plotter.interactor.installEventFilter(self)

        self.player_bar = TrajectoryPlayerBar(self, right_panel)
        self.slider_scrubber = self.player_bar.slider_scrubber
        self.btn_rewind = self.player_bar.btn_rewind
        self.btn_step_back = self.player_bar.btn_step_back
        self.btn_play = self.player_bar.btn_play
        self.btn_step_fwd = self.player_bar.btn_step_fwd
        self.btn_end = self.player_bar.btn_end
        self.btn_loop = self.player_bar.btn_loop
        self.slider_fps = self.player_bar.slider_fps
        self.lbl_traj_info = self.player_bar.lbl_info
        right_layout.addWidget(self.player_bar, 0)

        self.seq_inspector = SequenceInspectorWidget(self, right_panel)
        self.sequence_inspector = self.seq_inspector
        right_layout.addWidget(self.seq_inspector, 0)

        splitter.addWidget(right_panel)
        splitter.setSizes([450, 930])

        # Status bar progress bar & cancel button for async background jobs
        sb = self.statusBar()
        self.lbl_async_status = QLabel("")
        self.lbl_async_status.setStyleSheet("color: #94a3b8; font-size: 11px; padding-right: 6px;")
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setFixedWidth(160)
        self.progress_bar.setFixedHeight(14)
        self.progress_bar.setVisible(False)
        self.btn_cancel_task = QPushButton()
        self.btn_cancel_task.setFixedHeight(22)
        self.btn_cancel_task.setStyleSheet("padding: 2px 10px; font-size: 11px;")
        self.btn_cancel_task.clicked.connect(self.cancel_active_tasks)
        self.btn_cancel_task.setVisible(False)
        sb.addPermanentWidget(self.lbl_async_status)
        sb.addPermanentWidget(self.progress_bar)
        sb.addPermanentWidget(self.btn_cancel_task)

    # ------------------------------------------------------------------
    # 3D Click Mode Management (Inspect / Select / Measure)
    # ------------------------------------------------------------------
    def set_click_mode(self, mode: str) -> None:
        if mode not in self.CLICK_MODES:
            raise ValueError(f"Unsupported click mode: {mode!r}")
        self.click_mode = mode
        btn_map = {
            'inspect': getattr(self, 'btn_mode_inspect', None),
            'select': getattr(self, 'btn_mode_select', None),
            'measure': getattr(self, 'btn_mode_measure', None),
        }
        target_btn = btn_map.get(mode)
        if target_btn is not None:
            target_btn.blockSignals(True)
            target_btn.setChecked(True)
            target_btn.blockSignals(False)

    def on_scene_point_picked(self, point):
        if point is None or not self.atoms:
            return
        try:
            picked = np.array(point, dtype=float)
            coords = np.array([[a['x'], a['y'], a['z']] for a in self.atoms], dtype=float) - self.current_centroid
            dists = np.linalg.norm(coords - picked, axis=1)
            best_idx = int(np.argmin(dists))
        except Exception:
            return

        mode = getattr(self, 'click_mode', 'select')
        if mode == 'inspect':
            self.show_residue_hover_highlight(best_idx)
            a = self.atoms[best_idx]
            if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
                self.seq_inspector.scroll_to_residue(
                    a.get('chain') or 'A', int(a.get('resi', 0)), a.get('icode', '') or ''
                )
        elif mode == 'measure':
            self.add_ruler_atom(best_idx)
        else:
            self.sync_sequence_to_atom(best_idx)

    def sync_sequence_to_atom(self, atom_idx: int):
        """Scroll and focus the SequenceInspectorWidget on the residue containing ``atom_idx``."""
        if not self.atoms or not (0 <= atom_idx < len(self.atoms)):
            return
        a = self.atoms[atom_idx]
        ch = a.get('chain') or 'A'
        resi = int(a.get('resi', 0))
        icode = a.get('icode', '') or ''
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            cell = self.seq_inspector.scroll_to_residue(ch, resi, icode)
            if cell is not None:
                self.select_from_sequence_inspector(
                    cell.atom_indices,
                    f"resi {resi} and chain {ch}",
                    additive=False,
                    zoom=False,
                )

    # ------------------------------------------------------------------
    # Keyboard Shortcuts & Drag-and-Drop
    # ------------------------------------------------------------------
    def _is_text_input_focused(self) -> bool:
        fw = QApplication.focusWidget() or self.focusWidget()
        if fw is None:
            return False
        if isinstance(fw, (QLineEdit, QTextEdit, QSpinBox, QDoubleSpinBox)):
            return True
        if isinstance(fw, QComboBox) and fw.isEditable():
            return True
        return False

    def _handle_shortcut_key(self, event) -> bool:
        if self._is_text_input_focused():
            return False
        if event.modifiers() != Qt.NoModifier:
            return False
        key = event.key()
        if key == Qt.Key_Space:
            if self.trajectory is not None and self.trajectory.n_frames > 1:
                self.toggle_traj_play()
            return True
        if key == Qt.Key_Left:
            if self.trajectory is not None and self.trajectory.n_frames > 1:
                self.on_traj_prev_frame()
            return True
        if key == Qt.Key_Right:
            if self.trajectory is not None and self.trajectory.n_frames > 1:
                self.on_traj_next_frame()
            return True
        if key == Qt.Key_R:
            self.plotter.reset_camera()
            self.plotter.render()
            return True
        if key == Qt.Key_Escape:
            self.clear_selection()
            self.clear_ruler()
            return True
        return False

    def keyPressEvent(self, event):
        if self._handle_shortcut_key(event):
            event.accept()
            return
        super().keyPressEvent(event)

    def eventFilter(self, watched, event):
        if (
            hasattr(self, 'plotter')
            and watched is self.plotter.interactor
            and event.type() == QEvent.KeyPress
        ):
            if self._handle_shortcut_key(event):
                event.accept()
                return True
        return super().eventFilter(watched, event)

    def dragEnterEvent(self, event):
        if event.mimeData().hasUrls():
            for url in event.mimeData().urls():
                if url.isLocalFile() and url.toLocalFile().lower().endswith(self.SUPPORTED_DROP_EXTS):
                    event.acceptProposedAction()
                    return
        event.ignore()

    def dropEvent(self, event):
        if not event.mimeData().hasUrls():
            event.ignore()
            return
        for url in event.mimeData().urls():
            if not url.isLocalFile():
                continue
            path = url.toLocalFile()
            if not path.lower().endswith(self.SUPPORTED_DROP_EXTS):
                continue
            event.acceptProposedAction()
            if path.lower().endswith('.pdbqt'):
                self.load_pdbqt_file(path)
            else:
                try:
                    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                        text = f.read()
                except OSError as e:
                    QMessageBox.critical(self, self.t('dlg_error'), str(e))
                    return
                self.load_pdb_text(text, os.path.basename(path), filename_hint=os.path.basename(path))
            return
        event.ignore()

    def _on_control_rebuild(self, *_):
        if not self._in_preset:
            self.rebuild_timer.start()

    # ------------------------------------------------------------------
    # Overview & i18n
    # ------------------------------------------------------------------
    def refresh_overview(self):
        self.grp_overview.setTitle(self.t('grp_overview'))
        self.lbl_overview_title.setText(self.t('ov_title'))
        self.lbl_overview_subtitle.setText(self.t('ov_subtitle'))
        if self.last_load_info:
            self.lbl_overview_source.setText(self.t('ov_source_loaded', source=self.last_load_info['label']))
            self.lbl_overview_structure.setText(
                self.t(
                    'ov_structure_loaded',
                    atoms=self.last_load_info['total'],
                    poly=self.last_load_info['poly'],
                    lig=self.last_load_info['lig'],
                )
            )
        else:
            self.lbl_overview_source.setText(self.t('ov_source_empty'))
            self.lbl_overview_structure.setText(self.t('ov_structure_empty'))

        if self.last_parse_report is not None and (
            self.last_parse_report.exp_method != 'Unknown'
            or self.last_parse_report.title
            or self.last_parse_report.classification
        ):
            res_str = f"{self.last_parse_report.resolution:.2f} Å" if self.last_parse_report.resolution is not None else "N/A"
            self.lbl_overview_meta.setText(
                self.t(
                    'ov_meta_loaded',
                    method=self.last_parse_report.exp_method or "N/A",
                    res=res_str,
                    classification=self.last_parse_report.classification or "N/A",
                )
            )
        else:
            self.lbl_overview_meta.setText(self.t('ov_meta_empty'))

        r_mod = TRANSLATIONS[self.lang]['rep_modes']
        c_mod = TRANSLATIONS[self.lang]['color_modes']
        r_idx = min(max(0, self.combo_rep.currentIndex()), len(r_mod) - 1)
        c_idx = min(max(0, self.combo_color.currentIndex()), len(c_mod) - 1)
        self.lbl_overview_render.setText(
            self.t(
                'ov_render_summary',
                rep=r_mod[r_idx],
                color=c_mod[c_idx],
                theme=self.t('ov_theme_dark' if self.is_dark_bg else 'ov_theme_light'),
            )
        )

        if self.current_mesh_result is not None and self.current_mesh_result.n_faces > 0:
            cached_tmesh = self.current_mesh_result._tmesh
            if cached_tmesh is not None and len(cached_tmesh.vertices) > 0:
                faces = len(cached_tmesh.faces)
                watertight_txt = self.t('ov_mesh_watertight' if cached_tmesh.is_watertight else 'ov_mesh_not_watertight')
            else:
                faces = self.current_mesh_result.n_faces
                watertight_txt = self.t('ov_mesh_not_watertight')
            self.lbl_overview_mesh.setText(
                self.t('ov_mesh_summary', faces=faces, watertight=watertight_txt)
            )
        elif self.current_mesh is not None and len(self.current_mesh.vertices) > 0:
            self.lbl_overview_mesh.setText(
                self.t(
                    'ov_mesh_summary',
                    faces=len(self.current_mesh.faces),
                    watertight=self.t('ov_mesh_watertight' if self.current_mesh.is_watertight else 'ov_mesh_not_watertight'),
                )
            )
        else:
            self.lbl_overview_mesh.setText(self.t('ov_mesh_empty'))

    def update_language(self):
        self.update_base_language()
        if hasattr(self, 'act_open'):
            self.act_open.setText(self.t('btn_file'))
        if hasattr(self, 'act_smiles'):
            self.act_smiles.setText(self.t('menu_add_smiles'))
        if hasattr(self, 'act_morph'):
            self.act_morph.setText(self.t('btn_tool_morph'))
        self.setWindowTitle(self.t('ov_title'))
        if hasattr(self, 'btn_cancel_task'):
            self.btn_cancel_task.setText(self.t('btn_cancel_task'))

        # 4-Tab Sidebar titles
        self.sidebar_tabs.setTabText(0, self.t('tab_render'))
        self.sidebar_tabs.setTabText(1, self.t('tab_selection'))
        self.sidebar_tabs.setTabText(2, self.t('tab_analysis'))
        self.sidebar_tabs.setTabText(3, self.t('tab_docking'))

        # 3D Click Mode toolbar
        self.lbl_click_mode.setText(self.t('lbl_click_mode'))
        self.btn_mode_inspect.setText(self.t('mode_inspect'))
        self.btn_mode_inspect.setToolTip(self.t('mode_inspect_tip'))
        self.btn_mode_select.setText(self.t('mode_select'))
        self.btn_mode_select.setToolTip(self.t('mode_select_tip'))
        self.btn_mode_measure.setText(self.t('mode_measure'))
        self.btn_mode_measure.setToolTip(self.t('mode_measure_tip'))

        self.refresh_overview()
        self.grp_interactions.setTitle(self.t('grp_interactions'))
        self.btn_struct_report.setText(self.t('btn_struct_report'))
        self.btn_interaction_2d.setText(self.t('btn_interaction_2d'))

        self.grp_presets.setTitle(self.t('grp_presets'))
        self.btn_pre_pub.setText(self.t('pre_pub'))
        self.btn_pre_print.setText(self.t('pre_print'))
        self.btn_pre_stick.setText(self.t('pre_stick'))
        self.btn_pre_vdw.setText(self.t('pre_vdw'))

        self.grp_load.setTitle(self.t('grp_load'))
        self.txt_pdb.setPlaceholderText(self.t('pdb_placeholder'))
        self.btn_fetch.setText(self.t('btn_fetch'))
        self.btn_file.setText(self.t('btn_file'))
        self.lbl_model.setText(self.t('lbl_model'))
        if self.last_load_info:
            self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        else:
            self.lbl_status.setText(self.t('status_empty'))

        self.grp_rep.setTitle(self.t('grp_rep'))
        self.lbl_rep_title.setText(self.t('lbl_rep'))
        self.lbl_color_title.setText(self.t('lbl_color'))

        c1, c2 = self.combo_rep.currentIndex(), self.combo_color.currentIndex()
        self.combo_rep.blockSignals(True)
        self.combo_rep.clear()
        self.combo_rep.addItems(TRANSLATIONS[self.lang]['rep_modes'])
        self.combo_rep.setCurrentIndex(max(0, c1))
        self.combo_rep.blockSignals(False)

        self.combo_color.blockSignals(True)
        self.combo_color.clear()
        self.combo_color.addItems(TRANSLATIONS[self.lang]['color_modes'])
        self.combo_color.setCurrentIndex(max(0, c2))
        self.combo_color.blockSignals(False)

        self.lbl_shader_title.setText(self.t('lbl_shader'))
        c_sh = self.combo_shader.currentIndex()
        self.combo_shader.blockSignals(True)
        self.combo_shader.clear()
        self.combo_shader.addItems(TRANSLATIONS[self.lang]['shader_modes'])
        self.combo_shader.setCurrentIndex(max(0, c_sh))
        self.combo_shader.blockSignals(False)

        self.grp_comp.setTitle(self.t('grp_comp'))
        self.chk_polymer.setText(self.t('chk_polymer'))
        self.chk_organic.setText(self.t('chk_organic'))
        self.chk_inorganic.setText(self.t('chk_inorganic'))
        self.chk_solvent.setText(self.t('chk_solvent'))
        self.chk_interactions.setText(self.t('chk_interactions'))

        self.grp_settings.setTitle(self.t('grp_settings'))
        self.lbl_thick.setText(self.t('lbl_thick'))
        self.lbl_sat.setText(self.t('lbl_sat'))
        self.lbl_smooth.setText(self.t('lbl_smooth'))
        self.btn_bg_toggle.setText(self.t('btn_bg'))
        self.chk_autorotate.setText(self.t('chk_autorotate'))

        self.grp_cmd.setTitle(self.t('grp_cmd'))
        c3 = self.combo_sel_type.currentIndex()
        self.combo_sel_type.blockSignals(True)
        self.combo_sel_type.clear()
        self.combo_sel_type.addItems(TRANSLATIONS[self.lang]['sel_types'])
        self.combo_sel_type.setCurrentIndex(max(0, c3))
        self.combo_sel_type.blockSignals(False)
        self.update_sel_values()

        self.btn_sel_new.setText(self.t('btn_sel_new'))
        self.btn_sel_and.setText(self.t('btn_sel_and'))
        self.btn_sel_or.setText(self.t('btn_sel_or'))
        self.btn_sel_pocket.setText(self.t('btn_sel_pocket'))
        self.btn_sel_zoom.setText(self.t('btn_sel_zoom'))
        self.btn_sel_clear.setText(self.t('btn_sel_clear'))
        if not self.selected_indices:
            self.lbl_cmd_log.setText(self.t('cmd_log_empty'))

        self.grp_ruler.setTitle(self.t('grp_ruler'))
        self.lbl_ruler_mode.setText(self.t('lbl_ruler_mode'))
        r_idx = self.combo_ruler_mode.currentIndex()
        self.combo_ruler_mode.blockSignals(True)
        self.combo_ruler_mode.clear()
        self.combo_ruler_mode.addItems([
            self.t('ruler_mode_dist'),
            self.t('ruler_mode_angle'),
            self.t('ruler_mode_dihedral'),
        ])
        self.combo_ruler_mode.setCurrentIndex(max(0, r_idx))
        self.combo_ruler_mode.blockSignals(False)
        self.btn_ruler_apply.setText(self.t('btn_ruler_apply'))
        self.btn_ruler_clear.setText(self.t('btn_ruler_clear'))
        self.update_ruler_display()

        self.grp_docking.setTitle(self.t('grp_docking'))
        self.btn_load_pdbqt.setText(self.t('btn_load_pdbqt'))
        self.btn_docking_show_all.setText(self.t('btn_docking_show_all'))
        self.btn_docking_clear.setText(self.t('btn_docking_clear'))
        self.tbl_docking.setHorizontalHeaderLabels([
            self.t('docking_col_mode'),
            self.t('docking_col_affinity'),
            self.t('docking_col_rmsd'),
            self.t('docking_col_visible'),
        ])
        if self.docking_poses:
            best_aff = min(p.affinity for p in self.docking_poses)
            self.lbl_docking_status.setText(
                self.t('docking_status_loaded', source=self.docking_source_label or self.docking_filename, count=len(self.docking_poses), best=best_aff)
            )
        else:
            self.lbl_docking_status.setText(self.t('docking_status_empty'))

        self.grp_exp.setTitle(self.t('grp_exp'))
        self.btn_stl.setText(self.t('btn_stl'))
        self.btn_obj.setText(self.t('btn_obj'))
        self.btn_ply.setText(self.t('btn_ply'))
        self.btn_ray_png.setText(self.t('btn_png'))
        self.btn_export_struct.setText(self.t('btn_export_structure'))
        self.btn_export_sel.setText(self.t('btn_export_selection'))
        self.lbl_opacity.setText(self.t('lbl_opacity'))
        self.lbl_clip_near.setText(self.t('lbl_clip_near'))
        self.lbl_clip_far.setText(self.t('lbl_clip_far'))
        self.chk_ortho.setText(self.t('chk_ortho'))
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.update_language(self.lang)
        if hasattr(self, 'player_bar') and self.player_bar is not None:
            self.player_bar.update_language(self.lang)

    # ------------------------------------------------------------------
    # Selection Builder & Commands
    # ------------------------------------------------------------------
    def update_sel_values(self):
        t_idx = self.combo_sel_type.currentIndex()
        self.combo_sel_val.clear()

        if t_idx == 0:
            self.combo_sel_val.setEditable(False)
            chains = sorted(list(set(a['chain'] for a in self.atoms))) if self.atoms else ['A']
            self.combo_sel_val.addItems(chains)
        elif t_idx == 1:
            self.combo_sel_val.setEditable(True)
            self.combo_sel_val.setEditText("1-50")
        elif t_idx == 2:
            self.combo_sel_val.setEditable(True)
            resns = sorted(list(set(a['res_name'] for a in self.atoms))) if self.atoms else ['ALA', 'GLY', 'HEM']
            self.combo_sel_val.addItems(resns)
        elif t_idx == 3:
            self.combo_sel_val.setEditable(False)
            elems = sorted(list(set(a['elem'] for a in self.atoms))) if self.atoms else ['C', 'N', 'O', 'S']
            self.combo_sel_val.addItems(elems)
        elif t_idx == 4:
            self.combo_sel_val.setEditable(False)
            self.combo_sel_val.addItems(['polymer', 'organic', 'inorganic', 'solvent', 'backbone', 'sidechain', 'helix', 'sheet', 'coil'])
        elif t_idx == 5:
            self.combo_sel_val.setEditable(True)
            self.combo_sel_val.addItems([
                "within 5.0 of organic",
                "byres (within 4.5 of organic) and polymer",
                "within 4.0 of inorganic",
                "backbone and chain A",
                "helix and not solvent",
                "bfactor > 80",
            ])
            self.combo_sel_val.setEditText("within 5.0 of organic")

    def build_and_execute_cmd(self, op):
        if not self.atoms:
            return
        t_idx = self.combo_sel_type.currentIndex()
        val = self.combo_sel_val.currentText().strip()
        if not val:
            return

        if t_idx == 0:
            clause = f"chain {val}"
        elif t_idx == 1:
            clause = f"resi {val}"
        elif t_idx == 2:
            clause = f"resn {val}"
        elif t_idx == 3:
            clause = f"elem {val}"
        elif t_idx == 4:
            clause = val
        elif t_idx == 5:
            clause = val
        else:
            clause = val

        if op == "NEW" or not self.current_selection_string:
            self.current_selection_string = clause
        elif op == "AND":
            self.current_selection_string = f"({self.current_selection_string}) and ({clause})"
        elif op == "OR":
            self.current_selection_string = f"({self.current_selection_string}) or ({clause})"

        self.execute_engine_command(self.current_selection_string)

    def execute_engine_command(self, cmd):
        try:
            indices = SelectionEngine.select(cmd, self.atoms)
        except SelectionError as e:
            err_msg = str(e)
            self.lbl_cmd_log.setText(f"⚠️ {err_msg}")
            self.lbl_cmd_log.setStyleSheet("color: #f87171; font-weight: bold;")
            return
        except Exception as e:
            self.lbl_cmd_log.setText(str(e))
            self.lbl_cmd_log.setStyleSheet("color: #f87171; font-weight: bold;")
            return
        self.selected_indices = indices
        self.lbl_cmd_log.setText(f"[{cmd}] -> " + self.t('cmd_log_selected', count=len(indices)))
        self.lbl_cmd_log.setStyleSheet("color: #7ee787; font-weight: bold;")
        self.render_selection()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.sync_selection_from_indices(self.selected_indices)

    def select_binding_pocket(self):
        if not self.atoms:
            return
        has_org = any(a.get('category') == 'organic' for a in self.atoms)
        has_inorg = any(a.get('category') == 'inorganic' for a in self.atoms)
        if has_org:
            cmd = "(within 4.5 of organic) and polymer"
        elif has_inorg:
            cmd = "(within 4.5 of inorganic) and polymer"
        else:
            self.lbl_cmd_log.setText("No ligand or cofactor found in active structure.")
            self.lbl_cmd_log.setStyleSheet("color: #f5a623; font-weight: bold;")
            return
        self.current_selection_string = cmd
        self.execute_engine_command(cmd)
        if self.selected_indices:
            self.zoom_to_selection()

    def clear_selection(self):
        self.current_selection_string = ""
        self.selected_indices = set()
        self.lbl_cmd_log.setText(self.t('cmd_log_empty'))
        self.render_selection()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.sync_selection_from_indices(self.selected_indices)

    def select_from_sequence_inspector(self, atom_indices: list[int], pymol_cmd: str, additive: bool = False, zoom: bool = False):
        if not self.atoms:
            return
        if additive and self.current_selection_string:
            full_cmd = f"({self.current_selection_string}) or ({pymol_cmd})"
        else:
            full_cmd = pymol_cmd
        self.current_selection_string = full_cmd
        if additive:
            self.selected_indices = set(self.selected_indices) | set(atom_indices)
        else:
            self.selected_indices = set(atom_indices)
        self.lbl_cmd_log.setText(f"[{full_cmd}] -> " + self.t('cmd_log_selected', count=len(self.selected_indices)))
        self.lbl_cmd_log.setStyleSheet("color: #7ee787; font-weight: bold;")
        self.render_selection()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.sync_selection_from_indices(self.selected_indices)
        if zoom and self.selected_indices:
            self.zoom_to_selection()

    # ------------------------------------------------------------------
    # Dialogs, Morph & SMILES Integration
    # ------------------------------------------------------------------
    def show_interaction_diagram(self):
        if not self.atoms and not self.docking_poses:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('status_empty'))
            return
        combined_atoms = list(self.atoms)
        if self.docking_poses:
            active_pairs = self.get_active_docking_poses()
            for _, pose in active_pairs:
                for a in pose.atoms:
                    ac = dict(a)
                    ac['category'] = 'organic'
                    ac['is_het'] = True
                    ac['chain'] = ac.get('chain') or 'D'
                    ac['resi'] = 900 + int(pose.model_index)
                    ac['res_name'] = ac.get('res_name') or f"P{pose.model_index:02d}"
                    combined_atoms.append(ac)
        dlg = LigandDiagramDialog(self, combined_atoms, self.lang)
        self._last_diagram_dialog = dlg
        dlg.show()
        return dlg

    def open_morph_dialog(self):
        dlg = MorphDialog(self, atoms_A=self.atoms, lang=self.lang)
        self._last_morph_dialog = dlg
        dlg.exec()
        return dlg

    def load_morph_trajectory(self, morph_res: MorphResult):
        """Load a multi-model morph trajectory into the 3D viewer and start playback."""
        if not morph_res or not morph_res.frames_atoms:
            return
        self.pause_trajectory()
        self.cancel_active_tasks()

        self.raw_structure_text = ""
        self.last_parse_report = None
        self.atoms = [dict(a) for a in morph_res.frames_atoms[0]]
        self.bonds = PDBParser.find_bonds(self.atoms)
        self.n_models = morph_res.n_frames
        self.trajectory = morph_res.trajectory
        self.current_frame = 0
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()

        self.ruler_selected_atoms = []
        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)

        self.selected_indices = set()
        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)

        self.update_trajectory_ui_state()

        self.spin_model.blockSignals(True)
        self.spin_model.setRange(1, self.n_models)
        self.spin_model.setValue(1)
        self.spin_model.setEnabled(True)
        self.spin_model.blockSignals(False)

        self.last_load_info = {
            'base_label': f"Morph ({morph_res.n_frames} frames)",
            'label': f"Morph [{morph_res.method}, {morph_res.n_frames} frames]",
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a.get('category') == 'polymer'),
            'lig': sum(1 for a in self.atoms if a.get('category') == 'organic'),
        }
        self.lbl_status.setText(
            f"Morph Animation: {morph_res.n_frames} frames ({morph_res.loop_mode}) | "
            f"Atoms: {morph_res.n_atoms} | RMSD: {morph_res.rmsd_endpoints:.3f} Å"
        )
        self.refresh_overview()
        self.configure_3d_shading(reset_camera=True)
        self.rebuild_scene()
        self.plotter.reset_camera()
        self.play_trajectory()

    def open_smiles_dialog(self):
        has_protein = bool(self.atoms and any(a.get('category') == 'polymer' for a in self.atoms))
        dlg = SmilesInputDialog(self, lang=self.lang, has_protein=has_protein)
        self._last_smiles_dialog = dlg
        if dlg.exec() == QDialog.Accepted and dlg.generated_atoms:
            label = dlg.txt_name.text().strip() or "LIG"
            self.add_smiles_ligand(dlg.generated_atoms, label=label)

    @staticmethod
    def _allocate_unique_chain_id(existing_chains: set[str]) -> str:
        """Pick an unused chain ID without colliding even when all 26 A-Z letters are taken."""
        candidates = (
            ['L']
            + list("ZYXWVUTSRQPONMKJHGFEDCBA")
            + list("abcdefghijklmnopqrstuvwxyz")
            + list("0123456789")
        )
        for ch in candidates:
            if ch not in existing_chains:
                return ch
        idx = 1
        while f"L{idx}" in existing_chains:
            idx += 1
        return f"L{idx}"

    def add_smiles_ligand(self, ligand_atoms: list[dict], label: str = "LIG"):
        if not ligand_atoms:
            return

        is_first_load = (len(self.atoms) == 0)

        self.pause_trajectory()
        self.trajectory = None
        self.current_frame = 0
        self.n_models = 1
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        if hasattr(self, 'spin_model'):
            self.spin_model.blockSignals(True)
            self.spin_model.setRange(1, 1)
            self.spin_model.setValue(1)
            self.spin_model.setEnabled(False)
            self.spin_model.blockSignals(False)
        self.update_trajectory_ui_state()

        existing_chains = {str(a.get('chain', '')) for a in self.atoms}
        chain = self._allocate_unique_chain_id(existing_chains)

        start_serial = max([a.get('serial', 0) for a in self.atoms], default=0) + 1
        prepared_atoms = []
        for idx, atom in enumerate(ligand_atoms):
            ac = dict(atom)
            ac['chain'] = chain
            ac['serial'] = start_serial + idx
            prepared_atoms.append(ac)

        self.atoms.extend(prepared_atoms)
        self.bonds = PDBParser.find_bonds(self.atoms)

        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)

        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)

        prev_label = self.last_load_info.get('base_label', 'Structure') if self.last_load_info else 'Structure'
        self.last_load_info = {
            'base_label': prev_label,
            'label': f"{prev_label} + {label}" if not is_first_load else f"Ligand ({label})",
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a.get('category') == 'polymer'),
            'lig': sum(1 for a in self.atoms if a.get('category') == 'organic'),
        }
        self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        self.refresh_overview()
        if is_first_load:
            self.configure_3d_shading(reset_camera=True)
            self.rebuild_scene()
            self.plotter.reset_camera()
        else:
            self.rebuild_scene()
        self.plotter.render()

        QMessageBox.information(
            self,
            self.t('smiles_success_title'),
            self.t('smiles_success_msg', name=label, count=len(prepared_atoms)),
        )

    # ------------------------------------------------------------------
    # Structure Loading & Model Switching
    # ------------------------------------------------------------------
    def toggle_autorotate(self, state):
        self.rot_timer.start(30) if state else self.rot_timer.stop()

    def do_autorotate(self):
        self.plotter.camera.azimuth += 0.5
        self.plotter.render()

    def on_param_change(self):
        if self._in_preset:
            return
        self.refresh_overview()
        self.rebuild_timer.start()

    def fetch_pdb(self):
        code = self.txt_pdb.text().strip().upper()
        if len(code) < 4:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_code'))
        self.lbl_status.setText(self.t('status_fetching', code=code))
        self.btn_fetch.setEnabled(False)
        self.fetch_worker = FetchWorker(code)
        self.fetch_worker.finished_result.connect(self._on_fetch_result)
        self.fetch_worker.error.connect(lambda err: (
            self.btn_fetch.setEnabled(True),
            self.lbl_status.setText(self.t('status_empty')),
            QMessageBox.critical(self, self.t('dlg_error'), err),
        ))
        self.fetch_worker.start()

    def _on_fetch_result(self, res):
        self.btn_fetch.setEnabled(True)
        if getattr(res, 'is_alphafold', False):
            self.combo_color.blockSignals(True)
            self.combo_color.setCurrentIndex(5)
            self.combo_color.blockSignals(False)
        self.load_pdb_text(res.text, res.label, filename_hint=res.filename, async_load=True)

    def open_file_dialog(self):
        p, _ = QFileDialog.getOpenFileName(
            self,
            self.t('btn_file'),
            "",
            "Structure Files (*.pdb *.cif *.mmcif *.ent *.pdbqt *.txt)",
        )
        if p:
            if p.lower().endswith('.pdbqt'):
                self.load_pdbqt_file(p)
            else:
                try:
                    with open(p, 'r', encoding='utf-8', errors='ignore') as f:
                        text = f.read()
                except OSError as e:
                    QMessageBox.critical(self, self.t('dlg_error'), str(e))
                    return
                self.load_pdb_text(text, os.path.basename(p), filename_hint=os.path.basename(p), async_load=True)

    @staticmethod
    def _parse_structure_payload(text: str, label: str, filename_hint: str = "", cancel_token: CancelToken | None = None):
        if cancel_token is not None:
            cancel_token.check()
        atoms, report = parse_structure_text(text, filename_hint=filename_hint or label)
        if not atoms:
            return None
        if cancel_token is not None:
            cancel_token.check()
        bonds = PDBParser.find_bonds(atoms)
        n_models = getattr(report, 'n_models', 1)
        traj = None
        if n_models > 1:
            if cancel_token is not None:
                cancel_token.check()
            try:
                traj = Trajectory.from_structure_text(
                    text, filename_hint=filename_hint or label, base_atoms=atoms, label=label
                )
            except Exception:
                traj = None
        return (atoms, report, bonds, n_models, traj)

    def _apply_loaded_structure_payload(self, payload, text: str, label: str, async_build: bool = False):
        if payload is None:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
        atoms, report, bonds, n_models, traj = payload
        self.pause_trajectory()
        self.raw_structure_text = text
        self.atoms = atoms
        self.last_parse_report = report
        self.bonds = bonds

        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)

        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)

        self.n_models = n_models
        self.spin_model.blockSignals(True)
        self.spin_model.setRange(1, max(1, self.n_models))
        self.spin_model.setValue(1)
        self.spin_model.setEnabled(self.n_models > 1)
        self.spin_model.blockSignals(False)

        self.trajectory = traj
        self.current_frame = 0
        if hasattr(self, '_trajectory_vtk_cache'):
            self._trajectory_vtk_cache.clear()
        self.update_trajectory_ui_state()

        self.last_load_info = {
            'base_label': label,
            'label': f"{label} [Model 1/{self.n_models}]" if self.n_models > 1 else label,
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a['category'] == 'polymer'),
            'lig': sum(1 for a in self.atoms if a['category'] == 'organic'),
        }
        self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        self.refresh_overview()
        self.configure_3d_shading(reset_camera=True)
        self.rebuild_scene(async_build=async_build)
        if not async_build:
            self.plotter.reset_camera()

    def load_pdb_text(self, text, label, filename_hint="", async_load: bool = False):
        if (filename_hint or label).lower().endswith('.pdbqt'):
            return self.load_pdbqt_text(text, label=label)

        job_gen, token = self._next_generation('load')
        if not async_load:
            payload = self._parse_structure_payload(text, label, filename_hint=filename_hint)
            self._finish_task_token('load', job_gen)
            return self._apply_loaded_structure_payload(payload, text, label, async_build=False)

        self._set_busy_ui(self.t('status_loading_structure'))
        worker = ComputeWorker(
            self._parse_structure_payload,
            text,
            label,
            filename_hint=filename_hint,
            generation=job_gen,
            cancel_token=token,
            pass_token=True,
        )
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, payload):
            if g != self._load_gen or token.is_cancelled():
                return
            self._apply_loaded_structure_payload(payload, text, label, async_build=True)

        def _on_err(g, err_msg):
            if g != self._load_gen or token.is_cancelled():
                return
            QMessageBox.critical(self, self.t('dlg_error'), err_msg)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            self._finish_task_token('load', g)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def on_model_changed(self, model_num):
        if not self.raw_structure_text or self.n_models <= 1:
            return
        frame_idx = model_num - 1
        if hasattr(self, 'trajectory') and self.trajectory is not None and self.trajectory.n_frames > 1:
            self.set_trajectory_frame(frame_idx)
            return
        atoms, rep = parse_structure_text(self.raw_structure_text, model=model_num)
        if not atoms:
            return
        self.atoms = atoms
        if rep:
            self.last_parse_report = rep
        self.bonds = PDBParser.find_bonds(self.atoms)
        self.clear_ruler()
        max_idx = max(0, len(self.atoms) - 1)
        for sp in (self.spin_ruler_a1, self.spin_ruler_a2, self.spin_ruler_a3, self.spin_ruler_a4):
            sp.setRange(0, max_idx)
        self.clear_selection()
        self.update_sel_values()
        if hasattr(self, 'seq_inspector') and self.seq_inspector is not None:
            self.seq_inspector.load_atoms(self.atoms)
        base = self.last_load_info.get('base_label', self.last_load_info['label'].split(' [')[0])
        self.last_load_info = {
            'base_label': base,
            'label': f"{base} [Model {model_num}/{self.n_models}]",
            'total': len(self.atoms),
            'poly': sum(1 for a in self.atoms if a['category'] == 'polymer'),
            'lig': sum(1 for a in self.atoms if a['category'] == 'organic'),
        }
        self.lbl_status.setText(self.t('status_loaded', **self.last_load_info))
        self.refresh_overview()
        self.rebuild_scene()

    # ------------------------------------------------------------------
    # Controller Delegation (Preserves 100% of ViewerWindow API)
    # ------------------------------------------------------------------
    # SceneController
    def _remove_highlight_actor(self):
        return self.scene_controller.remove_highlight_actor()

    def show_residue_hover_highlight(self, atom_idx: int):
        return self.scene_controller.show_residue_hover_highlight(atom_idx)

    def clear_residue_hover_highlight(self):
        return self.scene_controller.clear_residue_hover_highlight()

    def zoom_to_selection(self):
        return self.scene_controller.zoom_to_selection()

    def _remove_selection_actor(self):
        return self.scene_controller.remove_selection_actor()

    def render_selection(self):
        return self.scene_controller.render_selection()

    def configure_3d_shading(self, reset_camera: bool = False):
        return self.scene_controller.configure_3d_shading(reset_camera=reset_camera)

    def toggle_background(self):
        return self.scene_controller.toggle_background()

    def _apply_preset_safely(self, rep, col, smooth=None, poly=True, org=True, inorg=True, solv=False, async_build: bool = False):
        return self.scene_controller.apply_preset_safely(
            rep, col, smooth=smooth, poly=poly, org=org, inorg=inorg, solv=solv, async_build=async_build
        )

    def apply_preset_publication(self, async_build: bool = False):
        return self._apply_preset_safely(rep=0, col=1, poly=True, org=True, inorg=True, solv=False, async_build=async_build)

    def apply_preset_print(self, async_build: bool = False):
        return self._apply_preset_safely(rep=3, col=0, smooth=40, poly=True, org=True, inorg=False, solv=False, async_build=async_build)

    def apply_preset_stick(self, async_build: bool = False):
        return self._apply_preset_safely(rep=1, col=0, poly=True, org=True, inorg=True, solv=False, async_build=async_build)

    def apply_preset_vdw(self, async_build: bool = False):
        return self._apply_preset_safely(rep=2, col=0, poly=True, org=True, inorg=True, solv=False, async_build=async_build)

    def _clear_scene_actors(self):
        return self.scene_controller.clear_scene_actors()

    def _apply_mesh_result(self, res, active_indices, r_mode, c_mode, s_mode, sat, reset_camera: bool = False):
        return self.scene_controller.apply_mesh_result(res, active_indices, r_mode, c_mode, s_mode, sat, reset_camera=reset_camera)

    def rebuild_scene(self, async_build: bool = False):
        return self.scene_controller.rebuild_scene(async_build=async_build)

    def _clear_interactions_actor(self):
        return self.scene_controller.clear_interactions_actor()

    def toggle_interactions(self, *_):
        return self.scene_controller.toggle_interactions()

    def _apply_interactions_result(self, inter: dict):
        return self.scene_controller.apply_interactions_result(inter)

    def render_interactions(self, async_compute: bool = False):
        return self.scene_controller.render_interactions(async_compute=async_compute)

    # StructureReportBuilder
    @staticmethod
    def _format_structure_report_html(*args, **kwargs) -> str:
        return StructureReportBuilder.format_structure_report_html(*args, **kwargs)

    def build_structure_report_html(self) -> str:
        return self.report_builder.build_structure_report_html()

    def show_structure_report(self, async_report: bool = False):
        return self.report_builder.show_structure_report(async_report=async_report)

    # RulerController
    def _clear_ruler_actors(self):
        return self.ruler_controller.clear_ruler_actors()

    def clear_ruler(self):
        return self.ruler_controller.clear_ruler()

    def _ruler_max_atoms(self) -> int:
        return self.ruler_controller.ruler_max_atoms()

    def on_ruler_mode_changed(self, *_):
        return self.ruler_controller.on_ruler_mode_changed()

    def add_ruler_atom(self, atom_idx: int):
        return self.ruler_controller.add_ruler_atom(atom_idx)

    def set_ruler_atoms(self, indices):
        return self.ruler_controller.set_ruler_atoms(indices)

    def apply_ruler_spins(self):
        return self.ruler_controller.apply_ruler_spins()

    def update_ruler_display(self):
        return self.ruler_controller.update_ruler_display()

    def render_ruler(self):
        return self.ruler_controller.render_ruler()

    # DockingController
    def open_pdbqt_dialog(self):
        return self.docking_controller.open_pdbqt_dialog()

    def load_pdbqt_file(self, path: str):
        return self.docking_controller.load_pdbqt_file(path)

    def load_pdbqt_text(self, text: str, label: str = "ligand_out.pdbqt"):
        return self.docking_controller.load_pdbqt_text(text, label=label)

    def select_docking_pose(self, row: int, exclusive: bool = True):
        return self.docking_controller.select_docking_pose(row, exclusive=exclusive)

    def on_docking_cell_clicked(self, row: int, col: int):
        return self.docking_controller.on_docking_cell_clicked(row, col)

    def on_docking_selection_changed(self):
        return self.docking_controller.on_docking_selection_changed()

    def on_docking_item_changed(self, item):
        return self.docking_controller.on_docking_item_changed(item)

    def check_all_docking_poses(self):
        return self.docking_controller.check_all_docking_poses()

    def clear_docking_poses(self):
        return self.docking_controller.clear_docking_poses()

    def get_active_docking_poses(self):
        return self.docking_controller.get_active_docking_poses()

    def _clear_docking_actors(self):
        return self.docking_controller.clear_docking_actors()

    def update_docking_scene(self, focus_row=None):
        return self.docking_controller.update_docking_scene(focus_row=focus_row)

    def _apply_docking_result(self, pose_polys, contact_info, active_count, thk, render):
        return self.docking_controller.apply_docking_result(pose_polys, contact_info, active_count, thk, render)

    def render_docking_poses(self, focus_row=None, render: bool = True, async_compute: bool = False):
        return self.docking_controller.render_docking_poses(focus_row=focus_row, render=render, async_compute=async_compute)

    # ExportController
    def export_mesh(self, ext: str):
        return self.export_controller.export_mesh(ext)

    def export_image(self):
        return self.export_controller.export_image()

    def export_structure(self, fmt: str | None = None, selection_only: bool = False, path: str | None = None):
        return self.export_controller.export_structure(fmt=fmt, selection_only=selection_only, path=path)

    def export_animation(self, path: str | None = None, fps: int | None = None):
        return self.export_controller.export_animation(path=path, fps=fps)

    # 3D Visualization Controls (Opacity, Z-Clipping, Camera Projection)
    def on_opacity_changed(self, value: int):
        return self.scene_controller.set_mesh_opacity(value / 100.0)

    def on_clipping_changed(self, *_):
        return self.scene_controller.apply_z_clipping()

    def on_camera_projection_toggled(self, *_):
        return self.scene_controller.set_camera_projection(self.chk_ortho.isChecked())

    # Trajectory Analysis Dialog
    def open_trajectory_analysis(self):
        if self.trajectory is None or self.trajectory.n_frames <= 1:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_no_trajectory'))
            return None
        dlg = TrajectoryAnalysisDialog(self.trajectory, lang=self.lang, parent=self)
        dlg.frame_selected.connect(self.set_trajectory_frame)
        self._last_traj_analysis_dialog = dlg
        dlg.show()
        return dlg

    # TrajectoryController
    def update_trajectory_ui_state(self):
        return self.trajectory_controller.update_trajectory_ui_state()

    def toggle_traj_play(self):
        return self.trajectory_controller.toggle_traj_play()

    def play_trajectory(self):
        return self.trajectory_controller.play_trajectory()

    def pause_trajectory(self):
        return self.trajectory_controller.pause_trajectory()

    def stop_trajectory(self):
        return self.trajectory_controller.stop_trajectory()

    def _on_traj_timer_tick(self):
        return self.trajectory_controller.on_traj_timer_tick()

    def on_traj_rewind(self):
        return self.trajectory_controller.on_traj_rewind()

    def on_traj_end(self):
        return self.trajectory_controller.on_traj_end()

    def on_traj_prev_frame(self):
        return self.trajectory_controller.on_traj_prev_frame()

    def on_traj_next_frame(self):
        return self.trajectory_controller.on_traj_next_frame()

    def on_scrubber_changed(self, value: int):
        return self.trajectory_controller.on_scrubber_changed(value)

    def on_traj_fps_changed(self, value: int):
        return self.trajectory_controller.on_traj_fps_changed(value)

    def set_trajectory_frame(self, frame_idx: int):
        return self.trajectory_controller.set_trajectory_frame(frame_idx)

    def _apply_frame_points(self, frame_idx: int):
        return self.trajectory_controller.apply_frame_points(frame_idx)
