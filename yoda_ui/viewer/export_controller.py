"""3D mesh (STL/OBJ/PLY) and high-resolution image (PNG/SVG) export controller."""
from __future__ import annotations

import os
from PySide6.QtWidgets import QFileDialog, QMessageBox


class ExportController:
    """Handles 3D print mesh exports and 2D publication image renders for ViewerWindow."""

    def __init__(self, viewer):
        self.v = viewer

    def export_mesh(self, ext: str):
        v = self.v
        tmesh = v.current_mesh_result.tmesh if v.current_mesh_result is not None else v.current_mesh
        if tmesh is None or len(tmesh.vertices) == 0:
            return QMessageBox.warning(v, v.t('dlg_error'), v.t('dlg_err_no_mesh'))
        v.current_mesh = tmesh
        path, _ = QFileDialog.getSaveFileName(v, "Save 3D Print File", f"molecule.{ext}", f"Files (*.{ext})")
        if path:
            try:
                tmesh.fix_normals()
                tmesh.export(path)
                QMessageBox.information(
                    v,
                    v.t('dlg_success'),
                    v.t(
                        'dlg_saved',
                        path=path,
                        status=v.t('dlg_watertight') if tmesh.is_watertight else v.t('dlg_not_watertight'),
                        faces=len(tmesh.faces),
                    ),
                )
            except Exception as e:
                QMessageBox.critical(v, v.t('dlg_error'), str(e))

    def export_image(self):
        v = self.v
        path, _ = QFileDialog.getSaveFileName(v, v.t('btn_png'), "molecule_render.png", "PNG Image (*.png);;SVG Image (*.svg)")
        if path:
            try:
                if path.lower().endswith('.svg'):
                    try:
                        v.plotter.save_graphic(path)
                    except Exception:
                        ppath = path[:-4] + '.png'
                        v.plotter.screenshot(ppath, scale=v.export_scale)
                        with open(path, 'w', encoding='utf-8') as f:
                            f.write(
                                f'<?xml version="1.0" encoding="UTF-8"?>\n'
                                f'<svg xmlns="http://www.w3.org/2000/svg" width="3200" height="2400">\n'
                                f'<image href="{os.path.basename(ppath)}" width="3200" height="2400"/>\n'
                                f'</svg>\n'
                            )
                else:
                    v.plotter.screenshot(path, scale=v.export_scale)
                QMessageBox.information(v, v.t('dlg_success'), v.t('dlg_img_saved', path=path))
            except Exception as e:
                QMessageBox.critical(v, v.t('dlg_error'), str(e))
