"""3D Structural Alignment window (Kabsch / TM-score)."""
from __future__ import annotations

import html as _html
import os
import numpy as np
import pyvista as pv
from pyvistaqt import QtInteractor
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox, QFileDialog, QGroupBox, QHBoxLayout, QLabel, QLineEdit,
    QMessageBox, QPushButton, QSplitter, QTextBrowser, QVBoxLayout, QWidget,
)

from yoda_core.meshing import cartoon_tubes
from yoda_core.structure import format_pdb, parse_structure_text
from yoda_core.structure_align import StructuralAligner, write_alignment_table
from ..dialogs.morph_dialog import MorphDialog
from ..workers import FetchWorker
from .base import BaseAppWindow


class StructuralAlignmentWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.atoms_A = []
        self.atoms_B = []
        self.last_align_result = None
        self._fetch_worker_A = None
        self._fetch_worker_B = None
        self.setup_ui()
        self.update_language()

    def closeEvent(self, event):
        for w_attr in ('_fetch_worker_A', '_fetch_worker_B'):
            w = getattr(self, w_attr, None)
            if w is not None and w.isRunning():
                w.cancel()
                w.wait(1000)
        if hasattr(self, 'plotter'):
            try:
                self.plotter.close()
            except Exception:
                pass
        super().closeEvent(event)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)
        splitter = QSplitter(Qt.Horizontal)
        main_layout.addWidget(splitter)

        left_panel = QWidget()
        left_lay = QVBoxLayout(left_panel)
        left_lay.setContentsMargins(16, 16, 16, 16)

        self.grp_str_a = QGroupBox()
        lay_a = QVBoxLayout(self.grp_str_a)
        row_a = QHBoxLayout()
        self.txt_pdb_a = QLineEdit()
        self.btn_fetch_a = QPushButton()
        self.txt_pdb_a.returnPressed.connect(lambda: self.fetch_pdb('A'))
        row_a.addWidget(self.txt_pdb_a)
        row_a.addWidget(self.btn_fetch_a)
        lay_a.addLayout(row_a)
        self.btn_file_a = QPushButton()
        lay_a.addWidget(self.btn_file_a)
        row_ca = QHBoxLayout()
        self.lbl_chain_a = QLabel()
        self.combo_chain_a = QComboBox()
        row_ca.addWidget(self.lbl_chain_a)
        row_ca.addWidget(self.combo_chain_a, 1)
        lay_a.addLayout(row_ca)
        self.lbl_status_a = QLabel()
        self.lbl_status_a.setStyleSheet("color: #8992a0; font-size: 11px;")
        lay_a.addWidget(self.lbl_status_a)
        left_lay.addWidget(self.grp_str_a)

        self.grp_str_b = QGroupBox()
        lay_b = QVBoxLayout(self.grp_str_b)
        row_b = QHBoxLayout()
        self.txt_pdb_b = QLineEdit()
        self.btn_fetch_b = QPushButton()
        self.txt_pdb_b.returnPressed.connect(lambda: self.fetch_pdb('B'))
        row_b.addWidget(self.txt_pdb_b)
        row_b.addWidget(self.btn_fetch_b)
        lay_b.addLayout(row_b)
        self.btn_file_b = QPushButton()
        lay_b.addWidget(self.btn_file_b)
        row_cb = QHBoxLayout()
        self.lbl_chain_b = QLabel()
        self.combo_chain_b = QComboBox()
        row_cb.addWidget(self.lbl_chain_b)
        row_cb.addWidget(self.combo_chain_b, 1)
        lay_b.addLayout(row_cb)
        self.lbl_status_b = QLabel()
        self.lbl_status_b.setStyleSheet("color: #8992a0; font-size: 11px;")
        lay_b.addWidget(self.lbl_status_b)
        left_lay.addWidget(self.grp_str_b)

        self.btn_align = QPushButton()
        self.btn_align.clicked.connect(self.run_alignment)
        left_lay.addWidget(self.btn_align)

        self.lbl_rmsd = QLabel()
        self.lbl_rmsd.setWordWrap(True)
        self.lbl_rmsd.setStyleSheet("font-size: 14px; font-weight: bold; color: #7ee787; padding: 6px 0;")
        left_lay.addWidget(self.lbl_rmsd)

        self.btn_save_pdb = QPushButton()
        self.btn_save_pdb.setEnabled(False)
        self.btn_save_pdb.clicked.connect(self.save_aligned_pdb)
        left_lay.addWidget(self.btn_save_pdb)

        self.btn_save_tsv = QPushButton()
        self.btn_save_tsv.setEnabled(False)
        self.btn_save_tsv.clicked.connect(self.save_alignment_tsv)
        left_lay.addWidget(self.btn_save_tsv)

        self.btn_morph = QPushButton()
        self.btn_morph.setEnabled(False)
        self.btn_morph.setStyleSheet("background-color: #0284c7; color: white; font-weight: bold; margin-top: 6px;")
        self.btn_morph.clicked.connect(self.open_morph_dialog)
        left_lay.addWidget(self.btn_morph)

        left_lay.addStretch()
        splitter.addWidget(left_panel)

        self.plotter = QtInteractor(central)
        self.plotter.set_background("#0a0c10")
        splitter.addWidget(self.plotter.interactor)
        splitter.setSizes([420, 960])

        self.btn_fetch_a.clicked.connect(lambda: self.fetch_pdb('A'))
        self.btn_fetch_b.clicked.connect(lambda: self.fetch_pdb('B'))
        self.btn_file_a.clicked.connect(lambda: self.open_file('A'))
        self.btn_file_b.clicked.connect(lambda: self.open_file('B'))

    def _populate_chain_combo(self, combo, atoms):
        combo.blockSignals(True)
        combo.clear()
        combo.addItem(self.t('chain_auto'), userData=None)
        chains = sorted({a['chain'] for a in atoms if a.get('category') == 'polymer'})
        for ch in chains:
            combo.addItem(f"Chain {ch}", userData=ch)
        combo.blockSignals(False)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('str_title'))
        self.grp_str_a.setTitle(self.t('grp_str_a'))
        self.grp_str_b.setTitle(self.t('grp_str_b'))
        self.txt_pdb_a.setPlaceholderText(self.t('pdb_placeholder'))
        self.txt_pdb_b.setPlaceholderText(self.t('pdb_placeholder'))
        self.btn_fetch_a.setText(self.t('btn_fetch'))
        self.btn_fetch_b.setText(self.t('btn_fetch'))
        self.btn_file_a.setText(self.t('btn_file'))
        self.btn_file_b.setText(self.t('btn_file'))
        self.lbl_chain_a.setText(self.t('lbl_chain_sel'))
        self.lbl_chain_b.setText(self.t('lbl_chain_sel'))
        self._populate_chain_combo(self.combo_chain_a, self.atoms_A)
        self._populate_chain_combo(self.combo_chain_b, self.atoms_B)
        self.btn_align.setText(self.t('btn_run_str_align'))
        self.btn_save_pdb.setText(self.t('btn_save_aligned_pdb'))
        self.btn_save_tsv.setText(self.t('btn_save_align_tsv'))
        self.btn_morph.setText(self.t('btn_tool_morph'))
        if self.last_align_result is None:
            self.lbl_rmsd.setText(self.t('lbl_rmsd_empty'))
        if not self.atoms_A:
            self.lbl_status_a.setText(self.t('status_empty'))
        if not self.atoms_B:
            self.lbl_status_b.setText(self.t('status_empty'))

    def fetch_pdb(self, sid):
        txt_w = self.txt_pdb_a if sid == 'A' else self.txt_pdb_b
        lbl_s = self.lbl_status_a if sid == 'A' else self.lbl_status_b
        btn_f = self.btn_fetch_a if sid == 'A' else self.btn_fetch_b
        code = txt_w.text().strip().upper()
        if len(code) < 4:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_code'))
        lbl_s.setText(self.t('status_fetching', code=code))
        btn_f.setEnabled(False)
        worker = FetchWorker(code)
        setattr(self, f'_fetch_worker_{sid}', worker)
        worker.finished_result.connect(lambda res: (
            btn_f.setEnabled(True),
            self._set_atoms(sid, parse_structure_text(res.text, filename_hint=res.filename)[0], res.label)
        ))
        worker.error.connect(lambda err: (
            btn_f.setEnabled(True),
            lbl_s.setText(self.t('status_empty')),
            QMessageBox.critical(self, self.t('dlg_error'), err)
        ))
        worker.start()

    def open_file(self, sid):
        path, _ = QFileDialog.getOpenFileName(self, self.t('btn_file'), "", "Structure Files (*.pdb *.cif *.mmcif *.ent *.txt)")
        if path:
            try:
                with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                    atoms, _ = parse_structure_text(f.read(), filename_hint=os.path.basename(path))
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))
                return
            self._set_atoms(sid, atoms, os.path.basename(path))

    def _set_atoms(self, sid, atoms, lbl):
        if not atoms:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('dlg_err_no_atoms'))
        if sid == 'A':
            self.atoms_A = atoms
            self.lbl_status_a.setText(self.t('status_loaded', label=lbl, total=len(atoms)))
            self._populate_chain_combo(self.combo_chain_a, atoms)
        else:
            self.atoms_B = atoms
            self.lbl_status_b.setText(self.t('status_loaded', label=lbl, total=len(atoms)))
            self._populate_chain_combo(self.combo_chain_b, atoms)
        self.last_align_result = None
        self.btn_save_pdb.setEnabled(False)
        self.btn_save_tsv.setEnabled(False)
        self.btn_morph.setEnabled(bool(self.atoms_A and self.atoms_B))
        self.lbl_rmsd.setText(self.t('lbl_rmsd_empty'))
        self.render_structures(self.atoms_A, self.atoms_B)

    def run_alignment(self):
        if not self.atoms_A or not self.atoms_B:
            return QMessageBox.warning(self, self.t('dlg_error'), self.t('err_str_missing'))
        try:
            ch_a = self.combo_chain_a.currentData() if self.combo_chain_a.count() > 0 else None
            ch_b = self.combo_chain_b.currentData() if self.combo_chain_b.count() > 0 else None
            res = StructuralAligner.align_detailed(self.atoms_A, self.atoms_B, chain_a=ch_a, chain_b=ch_b)
            self.last_align_result = res
            self.btn_save_pdb.setEnabled(True)
            self.btn_save_tsv.setEnabled(True)
            self.btn_morph.setEnabled(True)
            self.lbl_rmsd.setText(
                f"RMSD: {res.rmsd:.3f} Å | TM-Score: {res.tm_score:.4f} (Matched: {res.n_pairs} CA)\n"
                f"All-Pairs RMSD: {res.rmsd_all:.3f} Å ({res.n_all} pairs) | "
                f"Chains: {res.chain_a}:{res.chain_b} | Seq ID: {res.seq_identity * 100:.1f}%"
            )
            self.render_structures(self.atoms_A, res.atoms_b)
        except Exception as e:
            QMessageBox.critical(self, self.t('dlg_error'), self.t('err_str_align') + f"\n{str(e)}")

    def open_morph_dialog(self):
        target_b = self.last_align_result.atoms_b if self.last_align_result else self.atoms_B
        dlg = MorphDialog(self, atoms_A=self.atoms_A, atoms_B=target_b, lang=self.lang)
        self._last_morph_dialog = dlg
        dlg.exec()

    def save_aligned_pdb(self):
        if not self.last_align_result:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_save_aligned_pdb'), "aligned_mobile.pdb", "PDB Files (*.pdb)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(format_pdb(self.last_align_result.atoms_b))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def save_alignment_tsv(self):
        if not self.last_align_result:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_save_align_tsv'), "residue_distances.tsv", "TSV Files (*.tsv *.txt)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(write_alignment_table(self.last_align_result))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def render_structures(self, a_A, a_B):
        self.plotter.clear()
        try:
            self.plotter.renderer.remove_all_lights()
            headlight = pv.Light(light_type='headlight')
            headlight.intensity = 0.55
            self.plotter.add_light(headlight)
            key_l = pv.Light(position=(30, 45, 50), focal_point=(0, 0, 0), light_type='cameralight')
            key_l.intensity = 0.85
            self.plotter.add_light(key_l)
            self.plotter.enable_anti_aliasing('fxaa')
        except Exception:
            pass

        all_atoms = (a_A or []) + (a_B or [])
        if not all_atoms:
            self.plotter.render()
            return

        centroid = np.array([[a['x'], a['y'], a['z']] for a in all_atoms], float).mean(axis=0)

        def add_structure_cartoon(atoms, color):
            if not atoms:
                return
            active = list(range(len(atoms)))
            cols = np.tile(color, (len(atoms), 1))
            tubes = cartoon_tubes(atoms, active, cols, centroid, thickness=1.0)
            for t in tubes:
                t.cell_data.clear()
            if tubes:
                merged = tubes[0] if len(tubes) == 1 else pv.merge(tubes, merge_points=False).extract_surface(
                    pass_pointid=False, pass_cellid=False, algorithm='dataset_surface'
                )
                self.plotter.add_mesh(
                    merged, color=color, smooth_shading=True, lighting=True,
                    specular=0.6, specular_power=30.0, ambient=0.25, diffuse=0.75
                )

        col_a = (0.20, 0.80, 0.80)
        col_b = (0.95, 0.50, 0.20)
        if a_A:
            add_structure_cartoon(a_A, col_a)
        if a_B:
            add_structure_cartoon(a_B, col_b)

        legs = []
        if a_A:
            legs.append(["Structure A (Target)", col_a])
        if a_B:
            legs.append(["Structure B (Mobile)", col_b])
        if legs:
            self.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)

        self.plotter.reset_camera()
        self.plotter.render()


