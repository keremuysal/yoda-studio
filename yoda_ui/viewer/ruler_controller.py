"""Distance, angle, and 4-atom dihedral ruler controller for ViewerWindow."""
from __future__ import annotations

import numpy as np
import pyvista as pv

from yoda_core.geometry.primitives import compute_angle, compute_dihedral, compute_distance


class RulerController:
    """Manages 2-atom distance, 3-atom angle, and 4-atom dihedral ruler state and VTK actors."""

    def __init__(self, viewer):
        self.v = viewer

    def clear_ruler_actors(self):
        v = self.v
        if hasattr(v, 'ruler_actors') and v.ruler_actors:
            for act in v.ruler_actors:
                try:
                    v.plotter.remove_actor(act)
                except Exception:
                    pass
            v.ruler_actors.clear()
        if hasattr(v, 'ruler_label_actors') and v.ruler_label_actors:
            for act in v.ruler_label_actors:
                try:
                    v.plotter.remove_actor(act)
                except Exception:
                    pass
            v.ruler_label_actors.clear()

    def clear_ruler(self):
        v = self.v
        v.ruler_selected_atoms = []
        self.clear_ruler_actors()
        self.update_ruler_display()
        v.plotter.render()

    def ruler_max_atoms(self) -> int:
        idx = self.v.combo_ruler_mode.currentIndex()
        return 4 if idx == 2 else (3 if idx == 1 else 2)

    def on_ruler_mode_changed(self, *_):
        v = self.v
        max_n = self.ruler_max_atoms()
        if len(v.ruler_selected_atoms) > max_n:
            v.ruler_selected_atoms = v.ruler_selected_atoms[:max_n]
        if hasattr(v, 'sidebar_tabs') and v.isVisible() and max_n >= 3:
            v.sidebar_tabs.setCurrentIndex(2)
        v.lbl_ruler_atom3.setVisible(max_n >= 3)
        v.spin_ruler_a3.setVisible(max_n >= 3)
        v.lbl_ruler_atom4.setVisible(max_n >= 4)
        v.spin_ruler_a4.setVisible(max_n >= 4)
        v.set_click_mode('measure')
        self.update_ruler_display()
        self.render_ruler()

    def add_ruler_atom(self, atom_idx: int):
        v = self.v
        if not v.atoms or not (0 <= atom_idx < len(v.atoms)):
            return
        max_n = self.ruler_max_atoms()
        if len(v.ruler_selected_atoms) >= max_n:
            v.ruler_selected_atoms = [atom_idx]
        else:
            v.ruler_selected_atoms.append(atom_idx)
        self.update_ruler_display()
        self.render_ruler()

    def set_ruler_atoms(self, indices):
        v = self.v
        if not v.atoms:
            return
        max_n = self.ruler_max_atoms()
        valid = [int(i) for i in indices if 0 <= int(i) < len(v.atoms)][:max_n]
        v.ruler_selected_atoms = valid
        v.set_click_mode('measure')
        self.update_ruler_display()
        self.render_ruler()

    def apply_ruler_spins(self):
        v = self.v
        if not v.atoms:
            return
        max_n = self.ruler_max_atoms()
        spins = (v.spin_ruler_a1, v.spin_ruler_a2, v.spin_ruler_a3, v.spin_ruler_a4)
        idxs = [sp.value() for sp in spins[:max_n]]
        self.set_ruler_atoms(idxs)

    def update_ruler_display(self):
        v = self.v
        max_n = self.ruler_max_atoms()
        v.lbl_ruler_atom3.setVisible(max_n >= 3)
        v.spin_ruler_a3.setVisible(max_n >= 3)
        v.lbl_ruler_atom4.setVisible(max_n >= 4)
        v.spin_ruler_a4.setVisible(max_n >= 4)

        def _fmt_atom(slot_num, idx):
            if idx is None or idx >= len(v.atoms):
                return f"Atom {slot_num}: -"
            a = v.atoms[idx]
            return f"Atom {slot_num}: #{idx} {a['chain']}:{a['res_name']}{a['resi']} {a['name']} ({a['elem']})"

        sel = v.ruler_selected_atoms
        v.lbl_ruler_atom1.setText(_fmt_atom(1, sel[0] if len(sel) >= 1 else None))
        v.lbl_ruler_atom2.setText(_fmt_atom(2, sel[1] if len(sel) >= 2 else None))
        v.lbl_ruler_atom3.setText(_fmt_atom(3, sel[2] if len(sel) >= 3 else None))
        v.lbl_ruler_atom4.setText(_fmt_atom(4, sel[3] if len(sel) >= 4 else None))

        if len(sel) >= 1:
            v.spin_ruler_a1.blockSignals(True)
            v.spin_ruler_a1.setValue(sel[0])
            v.spin_ruler_a1.blockSignals(False)
        if len(sel) >= 2:
            v.spin_ruler_a2.blockSignals(True)
            v.spin_ruler_a2.setValue(sel[1])
            v.spin_ruler_a2.blockSignals(False)
        if len(sel) >= 3:
            v.spin_ruler_a3.blockSignals(True)
            v.spin_ruler_a3.setValue(sel[2])
            v.spin_ruler_a3.blockSignals(False)
        if len(sel) >= 4:
            v.spin_ruler_a4.blockSignals(True)
            v.spin_ruler_a4.setValue(sel[3])
            v.spin_ruler_a4.blockSignals(False)

        if max_n == 2:
            if len(sel) == 2 and all(i < len(v.atoms) for i in sel):
                d = compute_distance(v.atoms[sel[0]], v.atoms[sel[1]])
                v.lbl_ruler_result.setText(f"📏 Distance: {d:.2f} Å")
            else:
                v.lbl_ruler_result.setText(v.t('lbl_ruler_empty'))
        elif max_n == 3:
            if len(sel) == 3 and all(i < len(v.atoms) for i in sel):
                ang = compute_angle(v.atoms[sel[0]], v.atoms[sel[1]], v.atoms[sel[2]])
                d12 = compute_distance(v.atoms[sel[0]], v.atoms[sel[1]])
                d23 = compute_distance(v.atoms[sel[1]], v.atoms[sel[2]])
                v.lbl_ruler_result.setText(f"📐 Angle: {ang:.1f}°  (Leg 1: {d12:.2f} Å, Leg 2: {d23:.2f} Å)")
            elif len(sel) == 2 and all(i < len(v.atoms) for i in sel):
                d12 = compute_distance(v.atoms[sel[0]], v.atoms[sel[1]])
                v.lbl_ruler_result.setText(f"📏 Leg 1: {d12:.2f} Å — pick 3rd atom for angle")
            else:
                v.lbl_ruler_result.setText(v.t('lbl_ruler_empty'))
        else:
            if len(sel) == 4 and all(i < len(v.atoms) for i in sel):
                tor = compute_dihedral(v.atoms[sel[0]], v.atoms[sel[1]], v.atoms[sel[2]], v.atoms[sel[3]])
                d12 = compute_distance(v.atoms[sel[0]], v.atoms[sel[1]])
                d23 = compute_distance(v.atoms[sel[1]], v.atoms[sel[2]])
                d34 = compute_distance(v.atoms[sel[2]], v.atoms[sel[3]])
                v.lbl_ruler_result.setText(
                    v.t('lbl_ruler_result_dihedral', dihedral=tor, d1=d12, d2=d23, d3=d34)
                )
            elif len(sel) in (2, 3) and all(i < len(v.atoms) for i in sel):
                rem = 4 - len(sel)
                v.lbl_ruler_result.setText(
                    f"🔄 {len(sel)}/4 atom seçildi — dihedral için {rem} atom daha seçin"
                    if v.lang == 'tr' else f"🔄 {len(sel)}/4 atoms selected — pick {rem} more for dihedral"
                )
            else:
                v.lbl_ruler_result.setText(v.t('lbl_ruler_empty'))

    def render_ruler(self):
        v = self.v
        self.clear_ruler_actors()
        if not v.atoms or not v.ruler_selected_atoms:
            v.plotter.render()
            return

        thk = v.slider_thick.value() / 100.0
        coords = []
        for idx in v.ruler_selected_atoms:
            if idx < len(v.atoms):
                a = v.atoms[idx]
                coords.append(np.array([a['x'], a['y'], a['z']], float) - v.current_centroid)
        if not coords:
            return

        pts = np.array(coords, float)
        poly = pv.PolyData(pts)
        sphere = pv.Sphere(radius=1.8 * thk, theta_resolution=12, phi_resolution=12)
        spheres_mesh = poly.glyph(geom=sphere, orient=False, scale=False)
        act1 = v.plotter.add_mesh(spheres_mesh, color='#facc15', lighting=False)
        v.ruler_actors.append(act1)

        if len(pts) >= 2:
            segs = []
            for k in range(len(pts) - 1):
                segs.extend([2, k, k + 1])
            lines = np.array(segs)
            line_poly = pv.PolyData(pts, lines=lines)
            tube_mesh = line_poly.tube(radius=0.22 * thk, n_sides=8)
            act2 = v.plotter.add_mesh(tube_mesh, color='#38bdf8', lighting=False)
            v.ruler_actors.append(act2)

            # 3D in-scene measurement label via add_point_labels
            sel = v.ruler_selected_atoms
            label_pos = None
            label_text = None
            if len(pts) == 2 and len(sel) >= 2:
                d = compute_distance(v.atoms[sel[0]], v.atoms[sel[1]])
                label_pos = 0.5 * (pts[0] + pts[1])
                label_text = f"{d:.2f} Å"
            elif len(pts) == 3 and len(sel) >= 3:
                ang = compute_angle(v.atoms[sel[0]], v.atoms[sel[1]], v.atoms[sel[2]])
                label_pos = pts[1]
                label_text = f"{ang:.1f}°"
            elif len(pts) >= 4 and len(sel) >= 4:
                tor = compute_dihedral(v.atoms[sel[0]], v.atoms[sel[1]], v.atoms[sel[2]], v.atoms[sel[3]])
                label_pos = 0.5 * (pts[1] + pts[2])
                label_text = f"{tor:.1f}°"

            if label_pos is not None and label_text:
                try:
                    lbl_act = v.plotter.add_point_labels(
                        np.array([label_pos], dtype=float),
                        [label_text],
                        font_size=14,
                        text_color='#f8fafc',
                        shape_color='#0f172a',
                        shape_opacity=0.75,
                        point_size=0,
                        always_visible=True,
                        show_points=False,
                        reset_camera=False,
                    )
                    if lbl_act is not None:
                        if not hasattr(v, 'ruler_label_actors'):
                            v.ruler_label_actors = []
                        v.ruler_label_actors.append(lbl_act)
                except Exception:
                    pass

        v.plotter.render()
