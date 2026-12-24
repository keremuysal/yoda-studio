"""Conformational Transition and Morphing Wizard dialog."""
from __future__ import annotations

import os
from PySide6.QtCore import QObject, QThreadPool
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QFileDialog, QGroupBox, QHBoxLayout, QLabel,
    QLineEdit, QMessageBox, QProgressBar, QPushButton, QSpinBox, QVBoxLayout,
)

from yoda_core.morphing import MorphResult, interpolate_conformations
from yoda_core.structure import parse_structure_text
from ..i18n import TRANSLATIONS
from ..workers import CancelToken, ComputeWorker, FetchWorker


class MorphDialog(QDialog):
    """Conformational Transition and Morphing Wizard dialog."""

    def __init__(self, parent=None, atoms_A=None, atoms_B=None, lang: str | None = None):
        super().__init__(parent)
        self.parent_viewer = parent
        if lang is None:
            lang = getattr(parent, 'lang', 'tr') if parent is not None else 'tr'
        self.lang = lang if lang in TRANSLATIONS else 'tr'

        self.atoms_A = list(atoms_A) if atoms_A else []
        self.atoms_B = list(atoms_B) if atoms_B else []
        self.label_A = "Structure A" if self.atoms_A else ""
        self.label_B = "Structure B" if self.atoms_B else ""
        self.morph_result: MorphResult | None = None
        self._fetch_worker_A = None
        self._fetch_worker_B = None
        self.thread_pool = QThreadPool(self)
        self._morph_gen = 0
        self._morph_token: CancelToken | None = None
        self._inflight_signals: set[QObject] = set()

        self.setWindowTitle(self.t('morph_dialog_title'))
        self.setMinimumWidth(640)
        self._setup_ui()
        self._update_status_display()

    def t(self, key: str, **kwargs) -> str:
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['tr']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def cancel_morph(self):
        if self._morph_token is not None:
            self._morph_token.cancel()
            self._morph_token = None
        self._morph_gen += 1
        if hasattr(self, 'btn_generate'):
            self.btn_generate.setEnabled(True)
        if hasattr(self, 'progress_bar'):
            self.progress_bar.setVisible(False)
        if hasattr(self, 'btn_cancel_morph'):
            self.btn_cancel_morph.setVisible(False)

    def closeEvent(self, event):
        self.cancel_morph()
        self.thread_pool.clear()
        self.thread_pool.waitForDone(5000)
        for w_attr in ('_fetch_worker_A', '_fetch_worker_B'):
            w = getattr(self, w_attr, None)
            if w is not None and w.isRunning():
                w.cancel()
                w.wait(1000)
        super().closeEvent(event)

    def _setup_ui(self):
        lay = QVBoxLayout(self)
        lay.setSpacing(12)
        lay.setContentsMargins(16, 16, 16, 16)

        # Group A: Initial Structure
        self.grp_a = QGroupBox(self.t('morph_grp_a'))
        lay_a = QVBoxLayout(self.grp_a)
        row_a_top = QHBoxLayout()
        self.txt_pdb_a = QLineEdit()
        self.txt_pdb_a.setPlaceholderText(self.t('pdb_placeholder'))
        self.txt_pdb_a.returnPressed.connect(lambda: self._fetch_pdb('A'))
        self.btn_fetch_a = QPushButton(self.t('btn_fetch'))
        self.btn_fetch_a.clicked.connect(lambda: self._fetch_pdb('A'))
        self.btn_file_a = QPushButton(self.t('btn_file'))
        self.btn_file_a.clicked.connect(lambda: self._open_file('A'))
        row_a_top.addWidget(self.txt_pdb_a, 1)
        row_a_top.addWidget(self.btn_fetch_a)
        row_a_top.addWidget(self.btn_file_a)
        lay_a.addLayout(row_a_top)

        row_a_bot = QHBoxLayout()
        self.lbl_status_a = QLabel(self.t('status_empty'))
        self.lbl_status_a.setStyleSheet("color: #8992a0; font-size: 11px;")
        row_a_bot.addWidget(self.lbl_status_a, 1)

        has_viewer_atoms = (
            self.parent_viewer is not None
            and hasattr(self.parent_viewer, 'atoms')
            and bool(self.parent_viewer.atoms)
        )
        if has_viewer_atoms:
            self.btn_use_active_a = QPushButton(self.t('morph_btn_use_active'))
            self.btn_use_active_a.clicked.connect(self._use_active_for_a)
            row_a_bot.addWidget(self.btn_use_active_a)
        lay_a.addLayout(row_a_bot)
        lay.addWidget(self.grp_a)

        # Group B: Target Structure
        self.grp_b = QGroupBox(self.t('morph_grp_b'))
        lay_b = QVBoxLayout(self.grp_b)
        row_b_top = QHBoxLayout()
        self.txt_pdb_b = QLineEdit()
        self.txt_pdb_b.setPlaceholderText(self.t('pdb_placeholder'))
        self.txt_pdb_b.returnPressed.connect(lambda: self._fetch_pdb('B'))
        self.btn_fetch_b = QPushButton(self.t('btn_fetch'))
        self.btn_fetch_b.clicked.connect(lambda: self._fetch_pdb('B'))
        self.btn_file_b = QPushButton(self.t('btn_file'))
        self.btn_file_b.clicked.connect(lambda: self._open_file('B'))
        row_b_top.addWidget(self.txt_pdb_b, 1)
        row_b_top.addWidget(self.btn_fetch_b)
        row_b_top.addWidget(self.btn_file_b)
        lay_b.addLayout(row_b_top)

        self.lbl_status_b = QLabel(self.t('status_empty'))
        self.lbl_status_b.setStyleSheet("color: #8992a0; font-size: 11px;")
        lay_b.addWidget(self.lbl_status_b)
        lay.addWidget(self.grp_b)

        # Group Parameters
        self.grp_params = QGroupBox(self.t('morph_grp_params'))
        lay_params = QVBoxLayout(self.grp_params)

        row_p1 = QHBoxLayout()
        lbl_frames = QLabel(self.t('morph_lbl_frames'))
        self.spin_frames = QSpinBox()
        self.spin_frames.setRange(5, 120)
        self.spin_frames.setValue(30)
        self.spin_frames.setFixedWidth(70)

        lbl_loop = QLabel(self.t('morph_lbl_loop'))
        self.combo_loop = QComboBox()
        self.combo_loop.addItem(self.t('morph_loop_oneway'), userData='one_way')
        self.combo_loop.addItem(self.t('morph_loop_bounce'), userData='bounce')

        row_p1.addWidget(lbl_frames)
        row_p1.addWidget(self.spin_frames)
        row_p1.addSpacing(16)
        row_p1.addWidget(lbl_loop)
        row_p1.addWidget(self.combo_loop, 1)
        lay_params.addLayout(row_p1)

        row_p2 = QHBoxLayout()
        lbl_pacing = QLabel(self.t('morph_lbl_pacing'))
        self.combo_pacing = QComboBox()
        self.combo_pacing.addItem(self.t('morph_pacing_sinusoidal'), userData='sinusoidal')
        self.combo_pacing.addItem(self.t('morph_pacing_linear'), userData='linear')

        lbl_filter = QLabel(self.t('morph_lbl_filter'))
        self.combo_filter = QComboBox()
        self.combo_filter.addItem(self.t('morph_filter_auto'), userData='auto')
        self.combo_filter.addItem(self.t('morph_filter_backbone'), userData='backbone')

        row_p2.addWidget(lbl_pacing)
        row_p2.addWidget(self.combo_pacing, 1)
        row_p2.addSpacing(16)
        row_p2.addWidget(lbl_filter)
        row_p2.addWidget(self.combo_filter, 1)
        lay_params.addLayout(row_p2)

        row_p3 = QHBoxLayout()
        self.chk_pre_align = QCheckBox(self.t('morph_chk_prealign'))
        self.chk_pre_align.setChecked(True)
        self.chk_relax = QCheckBox(self.t('morph_chk_relax'))
        self.chk_relax.setChecked(True)
        row_p3.addWidget(self.chk_pre_align)
        row_p3.addWidget(self.chk_relax)
        lay_params.addLayout(row_p3)

        lay.addWidget(self.grp_params)

        # Status & Metrics
        self.lbl_summary = QLabel(self.t('morph_summary_empty'))
        self.lbl_summary.setStyleSheet("color: #7ee787; font-weight: bold; font-size: 12px; padding: 4px 0;")
        self.lbl_summary.setWordWrap(True)
        lay.addWidget(self.lbl_summary)

        row_prog = QHBoxLayout()
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setFixedHeight(14)
        self.progress_bar.setVisible(False)
        self.btn_cancel_morph = QPushButton(self.t('btn_cancel_task'))
        self.btn_cancel_morph.setFixedHeight(24)
        self.btn_cancel_morph.setStyleSheet("padding: 2px 10px; font-size: 11px;")
        self.btn_cancel_morph.clicked.connect(self.cancel_morph)
        self.btn_cancel_morph.setVisible(False)
        row_prog.addWidget(self.progress_bar, 1)
        row_prog.addWidget(self.btn_cancel_morph, 0)
        lay.addLayout(row_prog)

        # Action Buttons
        row_act = QHBoxLayout()
        self.btn_generate = QPushButton(self.t('morph_btn_generate'))
        self.btn_generate.setStyleSheet("background-color: #0284c7; color: white; font-weight: bold; padding: 6px 12px;")
        self.btn_generate.clicked.connect(lambda: self.generate_morph(async_run=True))

        self.btn_preview = QPushButton(self.t('morph_btn_preview'))
        self.btn_preview.setEnabled(False)
        self.btn_preview.setStyleSheet("background-color: #16a34a; color: white; font-weight: bold; padding: 6px 12px;")
        self.btn_preview.clicked.connect(self.preview_animation)

        self.btn_export = QPushButton(self.t('morph_btn_export'))
        self.btn_export.setEnabled(False)
        self.btn_export.clicked.connect(self.export_multi_model_pdb)

        self.btn_close = QPushButton("Close" if self.lang == 'en' else "Kapat")
        self.btn_close.clicked.connect(self.reject)

        row_act.addWidget(self.btn_generate)
        row_act.addWidget(self.btn_preview)
        row_act.addWidget(self.btn_export)
        row_act.addStretch()
        row_act.addWidget(self.btn_close)
        lay.addLayout(row_act)

    def _use_active_for_a(self):
        if self.parent_viewer is not None and getattr(self.parent_viewer, 'atoms', None):
            self.atoms_A = list(self.parent_viewer.atoms)
            label = getattr(self.parent_viewer, 'last_load_info', {}).get('base_label', 'Active Viewer Structure')
            self.label_A = label
            self._update_status_display()

    def _update_status_display(self):
        if self.atoms_A:
            lbl = self.label_A or "Loaded"
            self.lbl_status_a.setText(self.t('status_loaded', label=lbl, total=len(self.atoms_A)))
        else:
            self.lbl_status_a.setText(self.t('status_empty'))

        if self.atoms_B:
            lbl = self.label_B or "Loaded"
            self.lbl_status_b.setText(self.t('status_loaded', label=lbl, total=len(self.atoms_B)))
        else:
            self.lbl_status_b.setText(self.t('status_empty'))

    def _open_file(self, sid: str):
        path, _ = QFileDialog.getOpenFileName(
            self,
            self.t('btn_file'),
            "",
            "Structure Files (*.pdb *.cif *.mmcif *.ent *.txt)"
        )
        if path:
            try:
                with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                    atoms, _ = parse_structure_text(f.read(), filename_hint=os.path.basename(path))
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))
                return
            if not atoms:
                QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
                return
            if sid == 'A':
                self.atoms_A = atoms
                self.label_A = os.path.basename(path)
            else:
                self.atoms_B = atoms
                self.label_B = os.path.basename(path)
            self._update_status_display()
            self.morph_result = None
            self.btn_preview.setEnabled(False)
            self.btn_export.setEnabled(False)

    def _fetch_pdb(self, sid: str):
        txt_w = self.txt_pdb_a if sid == 'A' else self.txt_pdb_b
        lbl_s = self.lbl_status_a if sid == 'A' else self.lbl_status_b
        btn_f = self.btn_fetch_a if sid == 'A' else self.btn_fetch_b
        code = txt_w.text().strip().upper()
        if len(code) < 4:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_code'))
            return
        lbl_s.setText(self.t('status_fetching', code=code))
        btn_f.setEnabled(False)
        worker = FetchWorker(code)
        setattr(self, f'_fetch_worker_{sid}', worker)

        def on_ok(res):
            btn_f.setEnabled(True)
            atoms, _ = parse_structure_text(res.text, filename_hint=res.filename)
            if sid == 'A':
                self.atoms_A = atoms
                self.label_A = res.label
            else:
                self.atoms_B = atoms
                self.label_B = res.label
            self._update_status_display()
            self.morph_result = None
            self.btn_preview.setEnabled(False)
            self.btn_export.setEnabled(False)

        def on_err(err):
            btn_f.setEnabled(True)
            self._update_status_display()
            QMessageBox.critical(self, self.t('dlg_error'), err)

        worker.finished_result.connect(on_ok)
        worker.error.connect(on_err)
        worker.start()

    def _apply_morph_result(self, res: MorphResult):
        self.morph_result = res
        self.btn_preview.setEnabled(True)
        self.btn_export.setEnabled(True)
        relax_str = " (Relaxed)" if res.relaxation_applied else ""
        self.lbl_summary.setText(
            f"✅ {self.t('morph_summary_ready', frames=res.n_frames, atoms=res.n_atoms, rmsd=f'{res.rmsd_endpoints:.3f}')}{relax_str}"
        )

    def generate_morph(self, async_run: bool = False):
        if not self.atoms_A or not self.atoms_B:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('morph_err_missing_structures'))
            return

        n_frames = self.spin_frames.value()
        loop_mode = str(self.combo_loop.currentData() or 'one_way')
        method = str(self.combo_pacing.currentData() or 'sinusoidal')
        atom_filter = str(self.combo_filter.currentData() or 'auto')
        pre_align = self.chk_pre_align.isChecked()
        relax = self.chk_relax.isChecked()

        if self._morph_token is not None:
            self._morph_token.cancel()
        self._morph_gen += 1
        job_gen = self._morph_gen
        token = CancelToken(job_gen)
        self._morph_token = token

        if not async_run:
            try:
                self.btn_generate.setEnabled(False)
                self.lbl_summary.setText(self.t('morph_status_computing'))
                res = interpolate_conformations(
                    self.atoms_A,
                    self.atoms_B,
                    n_frames=n_frames,
                    method=method,
                    loop_mode=loop_mode,
                    pre_align=pre_align,
                    atom_filter=atom_filter,
                    relax=relax
                )
                self._apply_morph_result(res)
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), f"{self.t('morph_err_failed')}\n{str(e)}")
                self.lbl_summary.setText(self.t('morph_summary_empty'))
            finally:
                self.btn_generate.setEnabled(True)
            return

        self.btn_generate.setEnabled(False)
        self.btn_preview.setEnabled(False)
        self.btn_export.setEnabled(False)
        self.lbl_summary.setText(self.t('morph_status_computing'))
        self.progress_bar.setVisible(True)
        self.btn_cancel_morph.setVisible(True)

        atoms_a_snap = [dict(a) for a in self.atoms_A]
        atoms_b_snap = [dict(a) for a in self.atoms_B]
        worker = ComputeWorker(
            interpolate_conformations,
            atoms_a_snap,
            atoms_b_snap,
            n_frames=n_frames,
            method=method,
            loop_mode=loop_mode,
            pre_align=pre_align,
            atom_filter=atom_filter,
            relax=relax,
            generation=job_gen,
            cancel_token=token,
        )
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, res):
            if g != self._morph_gen or token.is_cancelled():
                return
            self._apply_morph_result(res)

        def _on_err(g, err_msg):
            if g != self._morph_gen or token.is_cancelled():
                return
            QMessageBox.critical(self, self.t('dlg_error'), f"{self.t('morph_err_failed')}\n{err_msg}")
            self.lbl_summary.setText(self.t('morph_summary_empty'))

        def _on_done(g):
            self._inflight_signals.discard(sig)
            if g != self._morph_gen:
                return
            self.btn_generate.setEnabled(True)
            self.progress_bar.setVisible(False)
            self.btn_cancel_morph.setVisible(False)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def preview_animation(self):
        if not self.morph_result:
            return
        viewer = self.parent_viewer
        if viewer is not None and hasattr(viewer, 'load_morph_trajectory'):
            viewer.load_morph_trajectory(self.morph_result)
            self.accept()
        elif viewer is not None and hasattr(viewer, 'home_window') and hasattr(viewer.home_window, 'viewer'):
            v = viewer.home_window.viewer
            v.load_morph_trajectory(self.morph_result)
            v.showMaximized()
            self.accept()
        elif hasattr(viewer, 'home_window') and hasattr(viewer.home_window, 'open_viewer'):
            viewer.home_window.open_viewer()
            viewer.home_window.viewer.load_morph_trajectory(self.morph_result)
            self.accept()
        else:
            self.accept()

    def export_multi_model_pdb(self):
        if not self.morph_result:
            return
        default_name = f"morph_{self.morph_result.n_frames}frames.pdb"
        path, _ = QFileDialog.getSaveFileName(
            self,
            self.t('morph_btn_export'),
            default_name,
            "PDB Files (*.pdb)"
        )
        if path:
            try:
                self.morph_result.save_pdb(path)
                QMessageBox.information(
                    self,
                    self.t('dlg_success'),
                    f"{self.t('morph_saved_success')}\n{path}"
                )
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), f"Save failed:\n{str(e)}")


