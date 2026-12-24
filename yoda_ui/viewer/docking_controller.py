"""Molecular Docking Pose Viewer controller for ViewerWindow."""
from __future__ import annotations

import os
import numpy as np
import pyvista as pv
from PySide6.QtCore import Qt
from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import QFileDialog, QMessageBox, QTableWidgetItem

from yoda_core.docking_io import (
    analyze_pose_contacts,
    compute_pose_colors,
    parse_pdbqt_text,
)
from yoda_core.viz.docking_mesh import build_pose_stick_mesh
from ..workers import ComputeWorker


class DockingController:
    """Manages PDBQT loading, docking pose table, 3D pose sticks, and receptor pocket H-bonds."""

    def __init__(self, viewer):
        self.v = viewer

    def open_pdbqt_dialog(self):
        v = self.v
        path, _ = QFileDialog.getOpenFileName(
            v,
            v.t('btn_load_pdbqt'),
            "",
            "AutoDock PDBQT Files (*.pdbqt *.pdb *.txt)",
        )
        if path:
            self.load_pdbqt_file(path)

    def load_pdbqt_file(self, path: str):
        v = self.v
        try:
            with open(path, 'r', encoding='utf-8', errors='ignore') as f:
                text = f.read()
        except OSError as e:
            QMessageBox.critical(v, v.t('dlg_error'), str(e))
            return []
        return self.load_pdbqt_text(text, label=os.path.basename(path))

    def load_pdbqt_text(self, text: str, label: str = "ligand_out.pdbqt"):
        v = self.v
        poses = parse_pdbqt_text(text)
        if not poses:
            QMessageBox.warning(v, v.t('dlg_error'), v.t('docking_err_empty'))
            return []

        v.docking_poses = poses
        v.docking_pose_colors = compute_pose_colors(poses)
        v.docking_filename = label
        v.docking_source_label = label

        best_aff = min(p.affinity for p in poses)
        best_row = next((idx for idx, p in enumerate(poses) if p.affinity == best_aff), 0)

        v._updating_docking_table = True
        try:
            v.tbl_docking.setRowCount(len(poses))
            for r, pose in enumerate(poses):
                it_mode = QTableWidgetItem(str(pose.model_index))
                it_mode.setTextAlignment(Qt.AlignCenter)
                it_aff = QTableWidgetItem(f"{pose.affinity:.2f}")
                it_aff.setTextAlignment(Qt.AlignCenter)
                it_rmsd = QTableWidgetItem(f"{pose.rmsd_lb:.3f}")
                it_rmsd.setTextAlignment(Qt.AlignCenter)

                it_vis = QTableWidgetItem("")
                it_vis.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                it_vis.setCheckState(Qt.Checked if r == best_row else Qt.Unchecked)

                if r == best_row:
                    green_bg = QBrush(QColor("#14532d"))
                    green_fg = QBrush(QColor("#4ade80"))
                    for it in (it_mode, it_aff, it_rmsd, it_vis):
                        it.setBackground(green_bg)
                        it.setForeground(green_fg)

                v.tbl_docking.setItem(r, 0, it_mode)
                v.tbl_docking.setItem(r, 1, it_aff)
                v.tbl_docking.setItem(r, 2, it_rmsd)
                v.tbl_docking.setItem(r, 3, it_vis)

            v.tbl_docking.selectRow(best_row)
        finally:
            v._updating_docking_table = False

        v.lbl_docking_status.setText(
            v.t('docking_status_loaded', source=label, count=len(poses), best=best_aff)
        )
        self.render_docking_poses(focus_row=best_row, render=True)
        if not v.atoms:
            v.plotter.reset_camera()
        return poses

    def select_docking_pose(self, row: int, exclusive: bool = True):
        v = self.v
        if not (0 <= row < len(v.docking_poses)):
            return
        v._updating_docking_table = True
        try:
            for r in range(v.tbl_docking.rowCount()):
                it_vis = v.tbl_docking.item(r, 3)
                if it_vis is None:
                    continue
                if exclusive:
                    it_vis.setCheckState(Qt.Checked if r == row else Qt.Unchecked)
                elif r == row:
                    it_vis.setCheckState(Qt.Checked)
            v.tbl_docking.selectRow(row)
        finally:
            v._updating_docking_table = False
        self.render_docking_poses(focus_row=row, render=True)

    def on_docking_cell_clicked(self, row: int, col: int):
        v = self.v
        if v._updating_docking_table or not (0 <= row < len(v.docking_poses)):
            return
        if col != 3:
            self.select_docking_pose(row, exclusive=True)

    def on_docking_selection_changed(self):
        v = self.v
        if v._updating_docking_table or not v.docking_poses:
            return
        row = v.tbl_docking.currentRow()
        if not (0 <= row < len(v.docking_poses)):
            return
        checked_rows = [
            r for r in range(v.tbl_docking.rowCount())
            if v.tbl_docking.item(r, 3) is not None and v.tbl_docking.item(r, 3).checkState() == Qt.Checked
        ]
        if len(checked_rows) <= 1 and checked_rows != [row]:
            v._updating_docking_table = True
            try:
                for r in range(v.tbl_docking.rowCount()):
                    it_vis = v.tbl_docking.item(r, 3)
                    if it_vis is not None:
                        it_vis.setCheckState(Qt.Checked if r == row else Qt.Unchecked)
            finally:
                v._updating_docking_table = False
        self.render_docking_poses(focus_row=row, render=True)

    def on_docking_item_changed(self, item):
        v = self.v
        if v._updating_docking_table or item is None or item.column() != 3:
            return
        self.render_docking_poses(focus_row=item.row(), render=True)

    def check_all_docking_poses(self):
        v = self.v
        if not v.docking_poses:
            return
        v._updating_docking_table = True
        try:
            for r in range(v.tbl_docking.rowCount()):
                it_vis = v.tbl_docking.item(r, 3)
                if it_vis is not None:
                    it_vis.setCheckState(Qt.Checked)
        finally:
            v._updating_docking_table = False
        self.render_docking_poses(focus_row=None, render=True)

    def clear_docking_poses(self):
        v = self.v
        v.docking_poses = []
        v.docking_pose_colors = []
        v.docking_filename = ""
        v.docking_source_label = ""
        v.docking_last_contacts = {'pocket_atom_indices': set(), 'pocket_residues': [], 'hbonds': []}
        v._updating_docking_table = True
        try:
            v.tbl_docking.setRowCount(0)
        finally:
            v._updating_docking_table = False
        v.lbl_docking_status.setText(v.t('docking_status_empty'))
        v.lbl_docking_contacts.setText("")
        self.clear_docking_actors()
        v.plotter.render()

    def get_active_docking_poses(self):
        v = self.v
        if not v.docking_poses:
            return []
        active = []
        for r in range(min(len(v.docking_poses), v.tbl_docking.rowCount())):
            it_vis = v.tbl_docking.item(r, 3)
            if it_vis is not None and it_vis.checkState() == Qt.Checked:
                active.append((r, v.docking_poses[r]))
        if not active:
            cur = v.tbl_docking.currentRow()
            if 0 <= cur < len(v.docking_poses):
                active.append((cur, v.docking_poses[cur]))
        return active

    def clear_docking_actors(self):
        v = self.v
        if hasattr(v, 'docking_pose_actors') and v.docking_pose_actors:
            for act in v.docking_pose_actors:
                try:
                    v.plotter.remove_actor(act)
                except Exception:
                    pass
            v.docking_pose_actors.clear()
        if hasattr(v, 'docking_hbond_actors') and v.docking_hbond_actors:
            for act in v.docking_hbond_actors:
                try:
                    v.plotter.remove_actor(act)
                except Exception:
                    pass
            v.docking_hbond_actors.clear()

    def update_docking_scene(self, focus_row=None):
        self.render_docking_poses(focus_row=focus_row, render=True)

    def apply_docking_result(self, pose_polys: list, contact_info: dict | None, active_count: int, thk: float, render: bool):
        v = self.v
        self.clear_docking_actors()
        if len(v.plotter.renderer.lights) == 0:
            v.configure_3d_shading(reset_camera=False)

        for poly in pose_polys:
            if poly is not None and poly.n_points > 0:
                act = v.plotter.add_mesh(
                    poly,
                    scalars='RGB',
                    rgb=True,
                    opacity=0.8,
                    smooth_shading=True,
                    lighting=True,
                )
                v.docking_pose_actors.append(act)

        if contact_info is not None:
            v.docking_last_contacts = contact_info
            pocket_residues = contact_info['pocket_residues']
            all_hbonds = contact_info['hbonds']

            v.selected_indices = set(contact_info['pocket_atom_indices'])
            v.render_selection()
            if hasattr(v, 'seq_inspector') and v.seq_inspector is not None:
                v.seq_inspector.sync_selection_from_indices(v.selected_indices)

            if all_hbonds:
                pts = []
                lines = []
                cur_p = 0
                for hb in all_hbonds:
                    a1, a2 = hb.get('atom1'), hb.get('atom2')
                    if a1 and a2:
                        p1 = np.array([a1['x'], a1['y'], a1['z']], float) - v.current_centroid
                        p2 = np.array([a2['x'], a2['y'], a2['z']], float) - v.current_centroid
                        pts.extend([p1, p2])
                        lines.extend([2, cur_p, cur_p + 1])
                        cur_p += 2
                if pts:
                    hb_poly = pv.PolyData(np.array(pts, float), lines=np.array(lines))
                    hb_tube = hb_poly.tube(radius=0.16 * thk, n_sides=8)
                    hb_act = v.plotter.add_mesh(hb_tube, color='#22d3ee', opacity=0.92, lighting=False)
                    v.docking_hbond_actors.append(hb_act)

            v.lbl_docking_contacts.setText(
                v.t('docking_contacts_info', pocket=len(pocket_residues), hbonds=len(all_hbonds))
            )
        else:
            v.lbl_docking_contacts.setText(
                v.t('docking_contacts_no_receptor', active=active_count, total=len(v.docking_poses))
            )

        if render:
            v.plotter.render()

    def render_docking_poses(self, focus_row=None, render: bool = True, async_compute: bool = False):
        v = self.v
        job_gen, token = v._next_generation('docking')
        if not v.docking_poses:
            self.clear_docking_actors()
            v._finish_task_token('docking', job_gen)
            if render:
                v.plotter.render()
            return

        active_pairs = self.get_active_docking_poses()
        if not active_pairs:
            self.clear_docking_actors()
            v.lbl_docking_contacts.setText("")
            v._finish_task_token('docking', job_gen)
            if render:
                v.plotter.render()
            return

        if not v.atoms and active_pairs[0][1].atoms:
            pts = np.array([[a['x'], a['y'], a['z']] for a in active_pairs[0][1].atoms], dtype=float)
            v.current_centroid = pts.mean(axis=0)

        thk = v.slider_thick.value() / 100.0
        if not v.docking_pose_colors or len(v.docking_pose_colors) != len(v.docking_poses):
            v.docking_pose_colors = compute_pose_colors(v.docking_poses)

        centroid_snap = np.array(v.current_centroid, dtype=float)
        pose_specs = [(pose, v.docking_pose_colors[r_idx]) for r_idx, pose in active_pairs]
        target_poses = [p for _, p in active_pairs]
        if focus_row is not None and 0 <= focus_row < len(v.docking_poses):
            if any(r == focus_row for r, _ in active_pairs):
                target_poses = [v.docking_poses[focus_row]]
        atoms_snap = [dict(a) for a in v.atoms] if v.atoms else None

        def _compute_docking():
            polys = []
            for pose, col_rgb in pose_specs:
                token.check()
                polys.append(
                    build_pose_stick_mesh(pose, centroid=centroid_snap, color_rgb=col_rgb, thickness=thk)
                )
            contact_info = None
            if atoms_snap:
                token.check()
                contact_info = analyze_pose_contacts(atoms_snap, target_poses, pocket_cutoff=4.5, hbond_cutoff=3.5)
            return polys, contact_info

        if not async_compute:
            polys, contact_info = _compute_docking()
            v._finish_task_token('docking', job_gen)
            self.apply_docking_result(polys, contact_info, len(active_pairs), thk, render)
            return

        v._set_busy_ui(v.t('status_computing_docking'))
        worker = ComputeWorker(_compute_docking, generation=job_gen, cancel_token=token)
        sig = worker.signals
        v._inflight_signals.add(sig)

        def _on_ok(g, payload):
            if g != v._docking_gen or token.is_cancelled():
                return
            polys, contact_info = payload
            self.apply_docking_result(polys, contact_info, len(active_pairs), thk, render)

        def _on_done(g):
            v._inflight_signals.discard(sig)
            v._finish_task_token('docking', g)

        sig.result_ready.connect(_on_ok)
        sig.finished.connect(_on_done)
        v.thread_pool.start(worker)
