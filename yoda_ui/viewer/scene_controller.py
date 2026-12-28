"""3D scene shading, mesh building, selection halos, hover highlight, and non-covalent interactions."""
from __future__ import annotations

import numpy as np
import pyvista as pv
from vtkmodules.vtkCommonDataModel import vtkPlane
from vtkmodules.util.numpy_support import numpy_to_vtk

from yoda_core.constants import CHAIN_COLORS, ELEMENTS, PLDDT_BINS
from yoda_core.meshing import MeshParams, build_mesh as _core_build_mesh
from yoda_core.sasa import RSA_BINS
from yoda_core.structure import (
    detect_non_covalent_interactions as _core_detect_interactions,
)
from ..theme import adjust_saturation
from ..workers import ComputeWorker, _structure_cache_key
from ._compat import resolve_app_attr


class SceneController:
    """Manages VTK scene actors, lighting, presets, selection halos, and interaction tubes."""

    def __init__(self, viewer):
        self.v = viewer

    # ------------------------------------------------------------------
    # Hover highlight & selection halo
    # ------------------------------------------------------------------
    def remove_highlight_actor(self):
        v = self.v
        if v.highlight_actor is not None:
            try:
                v.plotter.remove_actor(v.highlight_actor)
            except Exception:
                pass
            v.highlight_actor = None
        v._highlight_atom_idx = None

    def show_residue_hover_highlight(self, atom_idx: int):
        v = self.v
        if not v.atoms or not (0 <= atom_idx < len(v.atoms)):
            return
        v._highlight_atom_idx = atom_idx
        a = v.atoms[atom_idx]
        rel = np.array([a['x'], a['y'], a['z']], dtype=float) - v.current_centroid
        if v.highlight_actor is None:
            thk = v.slider_thick.value() / 100.0
            sphere = pv.Sphere(radius=2.5 * thk, center=(0.0, 0.0, 0.0), theta_resolution=16, phi_resolution=16)
            v.highlight_actor = v.plotter.add_mesh(
                sphere,
                color='#38bdf8',
                opacity=0.65,
                lighting=False,
                show_edges=False,
                reset_camera=False,
            )
        try:
            v.highlight_actor.SetPosition(float(rel[0]), float(rel[1]), float(rel[2]))
            v.highlight_actor.SetVisibility(True)
        except Exception:
            pass
        v.plotter.render()

    def clear_residue_hover_highlight(self):
        self.remove_highlight_actor()
        self.v.plotter.render()

    def zoom_to_selection(self):
        v = self.v
        if not v.selected_indices or not v.atoms:
            v.plotter.reset_camera()
            v.plotter.render()
            return
        coords = np.array([
            [v.atoms[i]['x'], v.atoms[i]['y'], v.atoms[i]['z']]
            for i in v.selected_indices if i < len(v.atoms)
        ], float)
        if len(coords) == 0:
            return
        rel = coords - v.current_centroid
        mn = rel.min(axis=0) - 4.0
        mx = rel.max(axis=0) + 4.0
        bounds = (float(mn[0]), float(mx[0]), float(mn[1]), float(mx[1]), float(mn[2]), float(mx[2]))
        v.plotter.reset_camera(bounds=bounds)
        v.plotter.render()

    def remove_selection_actor(self):
        v = self.v
        if v.selection_actor is not None:
            try:
                v.plotter.remove_actor(v.selection_actor)
            except Exception:
                pass
            v.selection_actor = None

    def render_selection(self):
        v = self.v
        self.remove_selection_actor()

        if not v.selected_indices or not v.atoms:
            v.plotter.render()
            return

        active_cats = set()
        if v.chk_polymer.isChecked():
            active_cats.add('polymer')
        if v.chk_organic.isChecked():
            active_cats.add('organic')
        if v.chk_inorganic.isChecked():
            active_cats.add('inorganic')
        if v.chk_solvent.isChecked():
            active_cats.add('solvent')

        valid_coords = []
        for i in v.selected_indices:
            if i < len(v.atoms) and v.atoms[i]['category'] in active_cats:
                valid_coords.append([v.atoms[i]['x'], v.atoms[i]['y'], v.atoms[i]['z']])

        if not valid_coords:
            v.plotter.render()
            return

        sel_coords = np.array(valid_coords) - v.current_centroid
        thk = v.slider_thick.value() / 100.0
        poly = pv.PolyData(sel_coords)

        sphere_geom = pv.Sphere(radius=2.2 * thk, theta_resolution=12, phi_resolution=12)
        halo_mesh = poly.glyph(geom=sphere_geom, orient=False, scale=False)

        v.selection_actor = v.plotter.add_mesh(
            halo_mesh,
            color='#ff00ff',
            opacity=0.45,
            lighting=False,
            show_edges=False,
        )
        v.plotter.render()

    # ------------------------------------------------------------------
    # Lighting, background & presets
    # ------------------------------------------------------------------
    def configure_3d_shading(self, reset_camera: bool = False):
        v = self.v
        try:
            v.plotter.renderer.remove_all_lights()
        except Exception:
            pass

        headlight = pv.Light(light_type='headlight')
        headlight.intensity = 0.50
        v.plotter.add_light(headlight)

        key_l = pv.Light(position=(40, 50, 60), focal_point=(0, 0, 0), light_type='cameralight')
        key_l.intensity = 0.90
        key_l.diffuse_color = (1.0, 0.98, 0.95)
        key_l.specular_color = (1.0, 1.0, 1.0)
        v.plotter.add_light(key_l)

        fill_l = pv.Light(position=(-50, 20, 30), focal_point=(0, 0, 0), light_type='cameralight')
        fill_l.intensity = 0.60
        fill_l.diffuse_color = (0.88, 0.93, 1.0)
        v.plotter.add_light(fill_l)

        rim_l = pv.Light(position=(0, -60, -40), focal_point=(0, 0, 0), light_type='cameralight')
        rim_l.intensity = 0.70
        rim_l.diffuse_color = (0.90, 0.95, 1.0)
        v.plotter.add_light(rim_l)

        try:
            v.plotter.enable_anti_aliasing('fxaa')
        except Exception:
            pass

        v.plotter.set_background('#0a0c10' if v.is_dark_bg else '#f8f9fb')
        if reset_camera:
            v.plotter.camera_position = 'iso'
            v.plotter.camera.zoom(1.25)

    def toggle_background(self):
        v = self.v
        v.is_dark_bg = not v.is_dark_bg
        v.plotter.set_background("#0a0c10" if v.is_dark_bg else "#f8f9fb")
        if v.silhouette_actor is not None:
            try:
                col = (0.88, 0.91, 0.94) if v.is_dark_bg else (0.06, 0.09, 0.16)
                v.silhouette_actor.GetProperty().SetColor(*col)
            except Exception:
                pass
        v.plotter.render()
        v.refresh_overview()

    def apply_preset_safely(self, rep, col, smooth=None, poly=True, org=True, inorg=True, solv=False, async_build: bool = False):
        v = self.v
        v._in_preset = True
        try:
            v.combo_rep.setCurrentIndex(rep)
            v.combo_color.setCurrentIndex(col)
            if smooth is not None:
                v.slider_smooth.setValue(smooth)
            v.chk_polymer.setChecked(poly)
            v.chk_organic.setChecked(org)
            v.chk_inorganic.setChecked(inorg)
            v.chk_solvent.setChecked(solv)
        finally:
            v._in_preset = False
        v.refresh_overview()
        v.rebuild_scene(async_build=async_build)

    # ------------------------------------------------------------------
    # Scene clearing & mesh rebuild
    # ------------------------------------------------------------------
    def clear_scene_actors(self):
        v = self.v
        if hasattr(v, '_trajectory_vtk_cache'):
            v._trajectory_vtk_cache.clear()
        if v.main_mesh_actor is not None:
            try:
                mapper = v.main_mesh_actor.GetMapper()
                if mapper is not None:
                    mapper.RemoveAllClippingPlanes()
            except Exception:
                pass
            try:
                v.plotter.remove_actor(v.main_mesh_actor)
            except Exception:
                pass
            v.main_mesh_actor = None
        if hasattr(v, '_clipping_planes'):
            v._clipping_planes.clear()
        if v.silhouette_actor is not None:
            try:
                v.plotter.remove_actor(v.silhouette_actor)
            except Exception:
                pass
            v.silhouette_actor = None
        self.remove_highlight_actor()
        self.remove_selection_actor()
        self.clear_interactions_actor()
        v._clear_ruler_actors()
        v._clear_docking_actors()
        try:
            v.plotter.remove_legend()
        except Exception:
            pass
        try:
            for bar_title in list(v.plotter.scalar_bars.keys()):
                v.plotter.remove_scalar_bar(bar_title)
        except Exception:
            pass

    def apply_mesh_result(
        self,
        res,
        active_indices: list[int],
        r_mode: int,
        c_mode: int,
        s_mode: int,
        sat: float,
        reset_camera: bool = False,
    ):
        v = self.v
        self.clear_scene_actors()

        if len(v.plotter.renderer.lights) == 0:
            self.configure_3d_shading(reset_camera=False)

        v.current_mesh_result = res
        v.current_mesh = None
        mesh_opacity = (v.slider_opacity.value() / 100.0) if hasattr(v, 'slider_opacity') else 1.0
        if res is not None:
            v.current_centroid = res.centroid

            if c_mode == 6:  # ESP
                mesh_kwargs = {
                    'scalars': 'ESP',
                    'cmap': ['#ef4444', '#ffffff', '#3b82f6'],
                    'clim': [-10.0, 10.0],
                    'show_edges': False,
                    'opacity': mesh_opacity,
                    'show_scalar_bar': False,
                }
            else:
                mesh_kwargs = {
                    'scalars': "RGB",
                    'rgb': True,
                    'show_edges': False,
                    'opacity': mesh_opacity,
                }
            if s_mode == 0:
                mesh_kwargs.update({
                    'pbr': True,
                    'metallic': 0.06,
                    'roughness': 0.35,
                    'smooth_shading': True,
                    'lighting': True,
                })
            elif s_mode == 1:
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': True,
                    'lighting': True,
                    'specular': 0.70,
                    'specular_power': 35.0,
                    'ambient': 0.25,
                    'diffuse': 0.75,
                })
            elif s_mode == 2:
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': True,
                    'lighting': True,
                    'specular': 0.15,
                    'specular_power': 10.0,
                    'ambient': 0.40,
                    'diffuse': 0.70,
                })
            elif s_mode == 3:
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': True,
                    'lighting': True,
                    'specular': 0.30,
                    'ambient': 0.45,
                    'diffuse': 0.60,
                })
            else:
                mesh_kwargs.update({
                    'pbr': False,
                    'smooth_shading': False,
                    'lighting': False,
                })

            v.main_mesh_actor = v.plotter.add_mesh(res.poly, **mesh_kwargs)
            if hasattr(v, '_trajectory_vtk_cache') and hasattr(v, 'current_frame'):
                if r_mode == 3:
                    v._trajectory_vtk_cache.put(v.current_frame, res.poly.copy(deep=True))
                else:
                    v._trajectory_vtk_cache.put(v.current_frame, numpy_to_vtk(res.poly.points, deep=True))
            if s_mode == 3:
                sil_col = '#e2e8f0' if v.is_dark_bg else '#0f172a'
                try:
                    v.silhouette_actor = v.plotter.add_silhouette(res.poly, color=sil_col, line_width=2.0)
                except Exception:
                    v.silhouette_actor = None

        filt = [v.atoms[i] for i in active_indices if i < len(v.atoms)]
        if c_mode == 0 and len(filt) > 0:
            tr_dict = {'H': 'Hidrojen', 'C': 'Karbon', 'N': 'Azot', 'O': 'Oksijen', 'S': 'Kükürt', 'P': 'Fosfor', 'F': 'Flor'}
            en_dict = {'H': 'Hydrogen', 'C': 'Carbon', 'N': 'Nitrogen', 'O': 'Oxygen', 'S': 'Sulfur', 'P': 'Phosphorus', 'F': 'Fluorine'}
            legs = [
                [
                    f"{el} - {tr_dict.get(el, el) if v.lang == 'tr' else en_dict.get(el, el)}",
                    adjust_saturation(ELEMENTS.get(el, ELEMENTS['DEFAULT'])['color'], sat)
                ]
                for el in sorted(set(a['elem'] for a in filt))
            ]
            if legs:
                v.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)
        elif c_mode == 2 and len(filt) > 0:
            all_chains = sorted({a['chain'] for a in v.atoms})
            ch_idx = {c: i for i, c in enumerate(all_chains)}
            legs = [
                [f"Chain {ch}", adjust_saturation(CHAIN_COLORS[ch_idx[ch] % len(CHAIN_COLORS)], sat)]
                for ch in sorted({a['chain'] for a in filt})
            ]
            if legs:
                v.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)
        elif c_mode == 5 and len(filt) > 0:
            legs = [
                ["> 90 (Very High)", adjust_saturation(PLDDT_BINS[0][1], sat)],
                ["70 - 90 (Confident)", adjust_saturation(PLDDT_BINS[1][1], sat)],
                ["50 - 70 (Low)", adjust_saturation(PLDDT_BINS[2][1], sat)],
                ["< 50 (Very Low)", adjust_saturation(PLDDT_BINS[3][1], sat)],
            ]
            v.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)
        elif c_mode == 6 and len(filt) > 0:
            title_text = "ESP (k_B T / e)"
            txt_color = '#0f172a' if not v.is_dark_bg else '#e2e8f0'
            try:
                v.plotter.add_scalar_bar(
                    title=title_text,
                    n_labels=5,
                    color=txt_color,
                    italic=False,
                    bold=False,
                    title_font_size=12,
                    label_font_size=10,
                )
            except Exception:
                pass
        elif c_mode == 7 and len(filt) > 0:
            if v.lang == 'tr':
                legs = [
                    [">= %50 RSA (Suya Açık)", adjust_saturation(RSA_BINS[0][1], sat)],
                    ["%20 - 50 RSA (Orta Erişilebilir)", adjust_saturation(RSA_BINS[1][1], sat)],
                    ["< %20 RSA (Gömülü Çekirdek)", adjust_saturation(RSA_BINS[2][1], sat)],
                ]
            else:
                legs = [
                    [">= 50% RSA (Highly Exposed)", adjust_saturation(RSA_BINS[0][1], sat)],
                    ["20 - 50% RSA (Partially Exposed)", adjust_saturation(RSA_BINS[1][1], sat)],
                    ["< 20% RSA (Buried Core)", adjust_saturation(RSA_BINS[2][1], sat)],
                ]
            v.plotter.add_legend(labels=legs, loc='upper right', bcolor=None)

        v.render_selection()
        if v.chk_interactions.isChecked():
            v.render_interactions()
        if v.ruler_selected_atoms:
            v.render_ruler()
        if v.docking_poses:
            v.render_docking_poses(render=False)
        self.apply_z_clipping(render=False)
        if hasattr(v, 'chk_ortho'):
            self.set_camera_projection(v.chk_ortho.isChecked(), render=False)
        if reset_camera:
            v.plotter.reset_camera()
        v.plotter.render()
        v.refresh_overview()

    def set_mesh_opacity(self, opacity: float, render: bool = True):
        """Set main mesh / surface opacity in [0.05, 1.0] without rebuilding geometry."""
        v = self.v
        val = max(0.05, min(1.0, float(opacity)))
        if v.main_mesh_actor is not None:
            try:
                v.main_mesh_actor.GetProperty().SetOpacity(val)
            except Exception:
                pass
        if render:
            v.plotter.render()

    def apply_z_clipping(self, render: bool = True):
        """Apply front/back Z-clipping planes (slabbing) to the main mesh mapper without actor leaks."""
        v = self.v
        if not hasattr(v, '_clipping_planes'):
            v._clipping_planes = []
        v._clipping_planes.clear()
        if v.main_mesh_actor is None:
            return
        mapper = v.main_mesh_actor.GetMapper()
        if mapper is None:
            return
        mapper.RemoveAllClippingPlanes()

        near_pct = v.slider_clip_near.value() if hasattr(v, 'slider_clip_near') else 0
        far_pct = v.slider_clip_far.value() if hasattr(v, 'slider_clip_far') else 100
        if near_pct <= 0 and far_pct >= 100:
            if render:
                v.plotter.render()
            return

        bounds = v.main_mesh_actor.GetBounds()
        if not bounds or len(bounds) < 6:
            return
        z_min, z_max = float(bounds[4]), float(bounds[5])
        span = max(1e-3, z_max - z_min)
        n_frac = max(0.0, min(0.98, near_pct / 100.0))
        f_frac = max(n_frac + 0.02, min(1.0, far_pct / 100.0))
        z_near = z_min + n_frac * span
        z_far = z_min + f_frac * span

        if near_pct > 0:
            p_near = vtkPlane()
            p_near.SetOrigin(0.0, 0.0, z_near)
            p_near.SetNormal(0.0, 0.0, 1.0)
            mapper.AddClippingPlane(p_near)
            v._clipping_planes.append(p_near)
        if far_pct < 100:
            p_far = vtkPlane()
            p_far.SetOrigin(0.0, 0.0, z_far)
            p_far.SetNormal(0.0, 0.0, -1.0)
            mapper.AddClippingPlane(p_far)
            v._clipping_planes.append(p_far)

        if render:
            v.plotter.render()

    def set_camera_projection(self, orthographic: bool, render: bool = True):
        """Switch between Orthographic (parallel) and Perspective camera projection."""
        v = self.v
        try:
            if orthographic:
                v.plotter.enable_parallel_projection()
            else:
                v.plotter.disable_parallel_projection()
        except Exception:
            pass
        if render:
            v.plotter.render()

    def rebuild_scene(self, async_build: bool = False):
        v = self.v
        if v.rebuild_timer.isActive():
            v.rebuild_timer.stop()
        job_gen, token = v._next_generation('scene')
        if not v.atoms:
            v._finish_task_token('scene', job_gen)
            if v.docking_poses:
                v.render_docking_poses(render=True)
            return

        cats = set()
        if v.chk_polymer.isChecked():
            cats.add('polymer')
        if v.chk_organic.isChecked():
            cats.add('organic')
        if v.chk_inorganic.isChecked():
            cats.add('inorganic')
        if v.chk_solvent.isChecked():
            cats.add('solvent')
        active_indices = [i for i, a in enumerate(v.atoms) if a.get('category') in cats]
        if not active_indices:
            self.clear_scene_actors()
            v.current_mesh_result = None
            v.current_mesh = None
            v.refresh_overview()
            v._finish_task_token('scene', job_gen)
            return v.plotter.render()

        r_mode = v.combo_rep.currentIndex()
        c_mode = v.combo_color.currentIndex()
        s_mode = v.combo_shader.currentIndex() if hasattr(v, 'combo_shader') else 0
        thk = v.slider_thick.value() / 100.0
        sat = v.slider_sat.value() / 100.0
        smt = v.slider_smooth.value()

        params = MeshParams(
            rep=r_mode,
            color_mode=c_mode,
            thickness=thk,
            saturation=sat,
            smooth_iters=smt,
        )

        build_mesh_fn = resolve_app_attr("build_mesh", _core_build_mesh)

        if not async_build:
            res = build_mesh_fn(v.atoms, v.bonds, active_indices, params)
            v._finish_task_token('scene', job_gen)
            self.apply_mesh_result(res, active_indices, r_mode, c_mode, s_mode, sat)
            return

        v._set_busy_ui(v.t('status_computing_scene'))
        atoms_snap = [dict(a) for a in v.atoms]
        bonds_snap = list(v.bonds)
        worker = ComputeWorker(
            build_mesh_fn,
            atoms_snap,
            bonds_snap,
            active_indices,
            params,
            generation=job_gen,
            cancel_token=token,
        )
        sig = worker.signals
        v._inflight_signals.add(sig)

        def _on_ok(g, res):
            if g != v._scene_gen or token.is_cancelled():
                return
            self.apply_mesh_result(res, active_indices, r_mode, c_mode, s_mode, sat)

        def _on_err(g, err_msg):
            if g != v._scene_gen or token.is_cancelled():
                return
            v.lbl_status.setText(err_msg)

        def _on_done(g):
            v._inflight_signals.discard(sig)
            v._finish_task_token('scene', g)

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        v.thread_pool.start(worker)

    # ------------------------------------------------------------------
    # Non-covalent interactions overlay
    # ------------------------------------------------------------------
    def clear_interactions_actor(self):
        v = self.v
        if v.interactions_actor is not None:
            try:
                v.plotter.remove_actor(v.interactions_actor)
            except Exception:
                pass
            v.interactions_actor = None
        if hasattr(v, 'interactions_actors') and v.interactions_actors:
            for act in v.interactions_actors:
                try:
                    v.plotter.remove_actor(act)
                except Exception:
                    pass
            v.interactions_actors.clear()

    def toggle_interactions(self, *_):
        v = self.v
        if v.chk_interactions.isChecked():
            self.render_interactions()
        else:
            self.clear_interactions_actor()
            v.plotter.render()

    def apply_interactions_result(self, inter: dict):
        v = self.v
        self.clear_interactions_actor()
        if not v.atoms or not v.chk_interactions.isChecked():
            v.plotter.render()
            return

        thk = v.slider_thick.value() / 100.0

        for key, radius_scale, color, opacity, set_primary in (
            ('disulfide_bridges', 0.25, '#fbbf24', 0.95, True),
            ('salt_bridges', 0.18, '#38bdf8', 0.85, False),
            ('hydrogen_bonds', 0.14, '#4ade80', 0.80, False),
        ):
            items = inter.get(key, [])
            if not items:
                continue
            pts = []
            lines = []
            cur_p = 0
            for item in items:
                a1, a2 = item.get('atom1'), item.get('atom2')
                if a1 and a2:
                    p1 = np.array([a1['x'], a1['y'], a1['z']], float) - v.current_centroid
                    p2 = np.array([a2['x'], a2['y'], a2['z']], float) - v.current_centroid
                    pts.extend([p1, p2])
                    lines.extend([2, cur_p, cur_p + 1])
                    cur_p += 2
            if pts:
                poly = pv.PolyData(np.array(pts, float), lines=np.array(lines))
                tube = poly.tube(radius=radius_scale * thk, n_sides=8)
                act = v.plotter.add_mesh(tube, color=color, opacity=opacity, lighting=False)
                v.interactions_actors.append(act)
                if set_primary:
                    v.interactions_actor = act

        v.plotter.render()

    def render_interactions(self, async_compute: bool = False):
        v = self.v
        job_gen, token = v._next_generation('interactions')
        if not v.atoms or not v.chk_interactions.isChecked():
            self.clear_interactions_actor()
            v._finish_task_token('interactions', job_gen)
            v.plotter.render()
            return

        cache_key = _structure_cache_key(v.atoms)
        if cache_key in v._interactions_cache:
            v._interactions_cache.move_to_end(cache_key)
            inter = v._interactions_cache[cache_key]
            v._finish_task_token('interactions', job_gen)
            self.apply_interactions_result(inter)
            return

        if not async_compute:
            inter = v.get_cached_interactions(v.atoms)
            v._finish_task_token('interactions', job_gen)
            self.apply_interactions_result(inter)
            return

        v._set_busy_ui(v.t('status_computing_interactions'))
        atoms_snap = [dict(a) for a in v.atoms]
        detect_fn = resolve_app_attr("detect_non_covalent_interactions", _core_detect_interactions)
        worker = ComputeWorker(
            detect_fn,
            atoms_snap,
            generation=job_gen,
            cancel_token=token,
        )
        sig = worker.signals
        v._inflight_signals.add(sig)

        def _on_ok(g, inter):
            if g != v._interactions_gen or token.is_cancelled():
                return
            v._interactions_cache[cache_key] = inter
            while len(v._interactions_cache) > v._cache_max_entries:
                v._interactions_cache.popitem(last=False)
            self.apply_interactions_result(inter)

        def _on_done(g):
            v._inflight_signals.discard(sig)
            v._finish_task_token('interactions', g)

        sig.result_ready.connect(_on_ok)
        sig.finished.connect(_on_done)
        v.thread_pool.start(worker)
