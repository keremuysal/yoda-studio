"""Trajectory & multi-model NMR playback controller for ViewerWindow."""
from __future__ import annotations

import numpy as np
import pyvista as pv
from vtkmodules.util.numpy_support import numpy_to_vtk

from yoda_core.meshing import MeshParams, build_mesh as _core_build_mesh
from ._compat import resolve_app_attr


class TrajectoryController:
    """Manages trajectory playback, scrubber sync, LRU VTK point updates, and overlay sync."""

    def __init__(self, viewer):
        self.v = viewer

    def update_trajectory_ui_state(self):
        v = self.v
        if not hasattr(v, 'player_bar') or v.player_bar is None:
            return
        has_traj = hasattr(v, 'trajectory') and v.trajectory is not None and v.trajectory.n_frames > 1
        v.player_bar.slider_scrubber.setEnabled(has_traj)
        v.player_bar.btn_rewind.setEnabled(has_traj)
        v.player_bar.btn_step_back.setEnabled(has_traj)
        v.player_bar.btn_play.setEnabled(has_traj)
        v.player_bar.btn_step_fwd.setEnabled(has_traj)
        v.player_bar.btn_end.setEnabled(has_traj)
        v.player_bar.btn_loop.setEnabled(has_traj)
        v.player_bar.slider_fps.setEnabled(has_traj)
        if hasattr(v.player_bar, 'btn_analyze'):
            v.player_bar.btn_analyze.setEnabled(has_traj)
        if hasattr(v.player_bar, 'btn_export_anim'):
            v.player_bar.btn_export_anim.setEnabled(has_traj)

        if has_traj:
            n = v.trajectory.n_frames
            v.player_bar.slider_scrubber.blockSignals(True)
            v.player_bar.slider_scrubber.setRange(0, n - 1)
            v.player_bar.slider_scrubber.setValue(0)
            v.player_bar.slider_scrubber.blockSignals(False)
            rmsd = v.trajectory.get_rmsd(0)
            tr = (v.lang == 'tr')
            v.player_bar.lbl_info.setText(
                f"Kare: 1/{n} | RMSD: {rmsd:.2f} Å" if tr else f"Frame: 1/{n} | RMSD: {rmsd:.2f} Å"
            )
        else:
            v.player_bar.slider_scrubber.setRange(0, 0)
            v.player_bar.slider_scrubber.setValue(0)
            tr = (v.lang == 'tr')
            v.player_bar.lbl_info.setText("Tek Model" if tr else "Single Model")

    def toggle_traj_play(self):
        v = self.v
        if not hasattr(v, 'trajectory') or v.trajectory is None or v.trajectory.n_frames <= 1:
            return
        if v.traj_timer.isActive():
            self.pause_trajectory()
        else:
            self.play_trajectory()

    def play_trajectory(self):
        v = self.v
        if not hasattr(v, 'trajectory') or v.trajectory is None or v.trajectory.n_frames <= 1:
            return
        fps = v.slider_fps.value() if hasattr(v, 'slider_fps') else 30
        interval = max(1, int(1000.0 / fps))
        v.traj_timer.setInterval(interval)
        v.traj_timer.start()
        v.btn_play.setText("⏸")
        v.btn_play.setToolTip(v.t('traj_pause'))

    def pause_trajectory(self):
        v = self.v
        if hasattr(v, 'traj_timer') and v.traj_timer.isActive():
            v.traj_timer.stop()
        if hasattr(v, 'btn_play'):
            v.btn_play.setText("▶")
            v.btn_play.setToolTip(v.t('traj_play'))

    def stop_trajectory(self):
        self.pause_trajectory()
        self.set_trajectory_frame(0)

    def on_traj_timer_tick(self):
        v = self.v
        if not hasattr(v, 'trajectory') or v.trajectory is None or v.trajectory.n_frames <= 1:
            self.pause_trajectory()
            return
        next_frame = v.current_frame + 1
        if next_frame >= v.trajectory.n_frames:
            if hasattr(v, 'btn_loop') and v.btn_loop.isChecked():
                next_frame = 0
            else:
                self.pause_trajectory()
                return
        self.set_trajectory_frame(next_frame)

    def on_traj_rewind(self):
        self.set_trajectory_frame(0)

    def on_traj_end(self):
        v = self.v
        if hasattr(v, 'trajectory') and v.trajectory is not None:
            self.set_trajectory_frame(v.trajectory.n_frames - 1)

    def on_traj_prev_frame(self):
        v = self.v
        if hasattr(v, 'trajectory') and v.trajectory is not None:
            self.set_trajectory_frame(max(0, v.current_frame - 1))

    def on_traj_next_frame(self):
        v = self.v
        if hasattr(v, 'trajectory') and v.trajectory is not None:
            self.set_trajectory_frame(min(v.trajectory.n_frames - 1, v.current_frame + 1))

    def on_scrubber_changed(self, value: int):
        self.set_trajectory_frame(value)

    def on_traj_fps_changed(self, value: int):
        v = self.v
        if hasattr(v, 'player_bar') and hasattr(v.player_bar, 'lbl_fps_val'):
            v.player_bar.lbl_fps_val.setText(str(value))
        if hasattr(v, 'traj_timer') and v.traj_timer.isActive():
            v.traj_timer.setInterval(max(1, int(1000.0 / value)))

    def set_trajectory_frame(self, frame_idx: int):
        v = self.v
        if not hasattr(v, 'trajectory') or v.trajectory is None:
            return
        if frame_idx < 0 or frame_idx >= v.trajectory.n_frames:
            return
        v.current_frame = frame_idx

        self.apply_frame_points(frame_idx)

        if hasattr(v, 'slider_scrubber'):
            v.slider_scrubber.blockSignals(True)
            v.slider_scrubber.setValue(frame_idx)
            v.slider_scrubber.blockSignals(False)

        if hasattr(v, 'spin_model'):
            v.spin_model.blockSignals(True)
            v.spin_model.setValue(frame_idx + 1)
            v.spin_model.blockSignals(False)

        rmsd = v.trajectory.get_rmsd(frame_idx)
        k = frame_idx + 1
        total = v.trajectory.n_frames
        if hasattr(v, 'lbl_traj_info'):
            info_txt = (
                f"Kare: {k}/{total} | RMSD: {rmsd:.2f} Å" if v.lang == 'tr'
                else f"Frame: {k}/{total} | RMSD: {rmsd:.2f} Å"
            )
            v.lbl_traj_info.setText(info_txt)

        if v.last_load_info:
            base = v.last_load_info.get('base_label', v.last_load_info['label'].split(' [')[0])
            v.last_load_info['label'] = f"{base} [Model {k}/{total}]"
            v.lbl_status.setText(v.t('status_loaded', **v.last_load_info))

    def apply_frame_points(self, frame_idx: int):
        v = self.v
        if v.main_mesh_actor is None or not hasattr(v, 'trajectory') or v.trajectory is None:
            return

        frame_coords = v.trajectory.get_frame_coords(frame_idx)
        for i, a in enumerate(v.atoms):
            if i < len(frame_coords):
                a['x'] = float(frame_coords[i, 0])
                a['y'] = float(frame_coords[i, 1])
                a['z'] = float(frame_coords[i, 2])
                a['model'] = frame_idx + 1

        r_mode = v.combo_rep.currentIndex()
        variable_topology = (r_mode == 3)
        build_mesh_fn = resolve_app_attr("build_mesh", _core_build_mesh)

        cached = v._trajectory_vtk_cache.get(frame_idx)
        res_frame = None
        if cached is None or (variable_topology and not isinstance(cached, pv.PolyData)):
            frame_atoms = v.trajectory.get_frame_atoms(frame_idx)
            cats = set()
            if v.chk_polymer.isChecked():
                cats.add('polymer')
            if v.chk_organic.isChecked():
                cats.add('organic')
            if v.chk_inorganic.isChecked():
                cats.add('inorganic')
            if v.chk_solvent.isChecked():
                cats.add('solvent')
            active_indices = [i for i, a in enumerate(frame_atoms) if a.get('category') in cats]
            if active_indices:
                params = MeshParams(
                    rep=r_mode,
                    color_mode=v.combo_color.currentIndex(),
                    thickness=v.slider_thick.value() / 100.0,
                    saturation=v.slider_sat.value() / 100.0,
                    smooth_iters=v.slider_smooth.value(),
                )
                res_frame = build_mesh_fn(
                    frame_atoms, v.bonds, active_indices, params, centroid=v.current_centroid
                )
                if res_frame is not None and res_frame.poly is not None:
                    if variable_topology:
                        cached = res_frame.poly.copy(deep=True)
                    else:
                        cached = numpy_to_vtk(res_frame.poly.points, deep=True)
                    v._trajectory_vtk_cache.put(frame_idx, cached)

        updated_poly = None
        mapper = v.main_mesh_actor.GetMapper()
        if cached is not None and mapper is not None:
            inp = mapper.GetInput()
            if isinstance(cached, pv.PolyData):
                mapper.SetInputData(cached)
                mapper.Modified()
                updated_poly = cached
            elif inp is not None and inp.GetPoints() is not None and cached.GetNumberOfTuples() == inp.GetNumberOfPoints():
                inp.GetPoints().SetData(cached)
                inp.Modified()
                updated_poly = inp
            else:
                if res_frame is None:
                    frame_atoms = v.trajectory.get_frame_atoms(frame_idx)
                    cats = {
                        c for c, chk in (
                            ('polymer', v.chk_polymer),
                            ('organic', v.chk_organic),
                            ('inorganic', v.chk_inorganic),
                            ('solvent', v.chk_solvent),
                        ) if chk.isChecked()
                    }
                    active_indices = [i for i, a in enumerate(frame_atoms) if a.get('category') in cats]
                    if active_indices:
                        params = MeshParams(
                            rep=r_mode,
                            color_mode=v.combo_color.currentIndex(),
                            thickness=v.slider_thick.value() / 100.0,
                            saturation=v.slider_sat.value() / 100.0,
                            smooth_iters=v.slider_smooth.value(),
                        )
                        res_frame = build_mesh_fn(
                            frame_atoms, v.bonds, active_indices, params, centroid=v.current_centroid
                        )
                if res_frame is not None and res_frame.poly is not None:
                    poly_copy = res_frame.poly.copy(deep=True)
                    v._trajectory_vtk_cache.put(frame_idx, poly_copy)
                    mapper.SetInputData(poly_copy)
                    mapper.Modified()
                    updated_poly = poly_copy

            v.current_mesh = None
            if res_frame is not None:
                v.current_mesh_result = res_frame
            elif v.current_mesh_result is not None and updated_poly is not None:
                v.current_mesh_result.poly = pv.wrap(updated_poly)
                v.current_mesh_result._tmesh = None

        if v.silhouette_actor is not None and updated_poly is not None:
            try:
                v.plotter.remove_actor(v.silhouette_actor)
            except Exception:
                pass
            sil_col = '#e2e8f0' if v.is_dark_bg else '#0f172a'
            try:
                v.silhouette_actor = v.plotter.add_silhouette(
                    pv.wrap(updated_poly), color=sil_col, line_width=2.0
                )
            except Exception:
                v.silhouette_actor = None

        if v.selected_indices:
            v.render_selection()

        if v.chk_interactions.isChecked():
            v.render_interactions()

        if v.ruler_selected_atoms:
            v.update_ruler_display()
            v.render_ruler()

        if hasattr(v, 'scene_controller'):
            v.scene_controller.apply_z_clipping(render=False)

        if (
            v.highlight_actor is not None
            and v._highlight_atom_idx is not None
            and 0 <= v._highlight_atom_idx < len(v.atoms)
        ):
            ha = v.atoms[v._highlight_atom_idx]
            rel = np.array([ha['x'], ha['y'], ha['z']], dtype=float) - v.current_centroid
            try:
                v.highlight_actor.SetPosition(float(rel[0]), float(rel[1]), float(rel[2]))
            except Exception:
                pass

        v.plotter.render()
