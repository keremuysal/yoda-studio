"""3D mesh (STL/OBJ/PLY), structure (PDB/mmCIF/SDF), image (PNG/SVG), and animation (GIF/MP4) export controller."""
from __future__ import annotations

import importlib.util
import os
import shutil

from PySide6.QtWidgets import QFileDialog, QMessageBox

from yoda_core.io import format_mmcif, format_pdb, format_sdf


def _has_mp4_backend() -> bool:
    """Return True if ffmpeg or imageio_ffmpeg is available for MP4 export."""
    if shutil.which("ffmpeg") is not None:
        return True
    return importlib.util.find_spec("imageio_ffmpeg") is not None


class ExportController:
    """Handles 3D mesh, structure (PDB/mmCIF/SDF), image, and animation exports for ViewerWindow."""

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

    def export_structure(self, fmt: str | None = None, selection_only: bool = False, path: str | None = None) -> bool:
        """Save active structure or active selection as PDB, mmCIF, or SDF (OSError-protected)."""
        v = self.v
        if not v.atoms:
            QMessageBox.warning(v, v.t('dlg_error'), v.t('status_empty'))
            return False

        if selection_only:
            if not v.selected_indices:
                QMessageBox.warning(v, v.t('dlg_error'), v.t('err_no_selection'))
                return False
            idx_list = sorted(i for i in v.selected_indices if 0 <= i < len(v.atoms))
            target_atoms = [v.atoms[i] for i in idx_list]
            idx_map = {old: new for new, old in enumerate(idx_list)}
            target_bonds = [
                (idx_map[b[0]], idx_map[b[1]])
                for b in (v.bonds or [])
                if b[0] in idx_map and b[1] in idx_map
            ]
        else:
            target_atoms = list(v.atoms)
            target_bonds = list(v.bonds) if v.bonds else None

        if not path:
            default_ext = (fmt or "cif").lower().lstrip(".")
            default_name = f"selection.{default_ext}" if selection_only else f"structure.{default_ext}"
            path, _ = QFileDialog.getSaveFileName(
                v,
                v.t('btn_export_structure'),
                default_name,
                "mmCIF (*.cif *.mmcif);;PDB (*.pdb);;SDF (*.sdf)",
            )
        if not path:
            return False

        ext = (fmt or os.path.splitext(path)[1].lstrip(".") or "cif").lower()
        entry_id = (v.last_load_info or {}).get("label", "YODA").split()[0] if v.last_load_info else "YODA"
        if ext in ("cif", "mmcif"):
            text = format_mmcif(target_atoms, entry_id=entry_id)
        elif ext == "sdf":
            text = format_sdf(target_atoms, bonds=target_bonds, title=entry_id)
        else:
            text = format_pdb(target_atoms)

        try:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            QMessageBox.information(v, v.t('dlg_success'), v.t('dlg_struct_saved', path=path))
            return True
        except OSError as exc:
            QMessageBox.critical(v, v.t('dlg_error'), str(exc))
            return False

    def export_animation(self, path: str | None = None, fps: int | None = None) -> bool:
        """Export trajectory frames as GIF (PIL.Image, zero extra deps) or MP4 (with ffmpeg check)."""
        v = self.v
        if not hasattr(v, 'trajectory') or v.trajectory is None or v.trajectory.n_frames <= 1:
            QMessageBox.warning(v, v.t('dlg_error'), v.t('err_no_trajectory'))
            return False

        if not path:
            path, _ = QFileDialog.getSaveFileName(
                v,
                v.t('btn_export_anim'),
                "trajectory.gif",
                "Animated GIF (*.gif);;MP4 Video (*.mp4)",
            )
        if not path:
            return False

        ext = os.path.splitext(path)[1].lower()
        if ext == ".mp4" and not _has_mp4_backend():
            QMessageBox.warning(v, v.t('dlg_error'), v.t('err_mp4_no_ffmpeg'))
            return False

        use_fps = int(fps if fps is not None else (v.slider_fps.value() if hasattr(v, 'slider_fps') else 15))
        use_fps = max(1, min(60, use_fps))
        duration_ms = max(20, int(round(1000.0 / use_fps)))

        was_playing = hasattr(v, 'traj_timer') and v.traj_timer.isActive()
        if was_playing:
            v.pause_trajectory()
        orig_frame = v.current_frame

        frames_rgb = []
        try:
            for idx in range(v.trajectory.n_frames):
                v.set_trajectory_frame(idx)
                img = v.plotter.screenshot(return_img=True)
                if img is not None:
                    frames_rgb.append(img)
        finally:
            v.set_trajectory_frame(orig_frame)
            if was_playing:
                v.play_trajectory()

        if not frames_rgb:
            QMessageBox.warning(v, v.t('dlg_error'), v.t('err_no_trajectory'))
            return False

        try:
            if ext == ".mp4":
                import subprocess
                import tempfile
                from PIL import Image

                ffmpeg_bin = shutil.which("ffmpeg")
                if not ffmpeg_bin:
                    import imageio_ffmpeg
                    ffmpeg_bin = imageio_ffmpeg.get_ffmpeg_exe()
                with tempfile.TemporaryDirectory() as tmpdir:
                    for i, arr in enumerate(frames_rgb):
                        Image.fromarray(arr).save(os.path.join(tmpdir, f"frame_{i:05d}.png"))
                    subprocess.run(
                        [
                            ffmpeg_bin, "-y", "-framerate", str(use_fps),
                            "-i", os.path.join(tmpdir, "frame_%05d.png"),
                            "-pix_fmt", "yuv420p", path,
                        ],
                        check=True,
                        stdout=subprocess.DEVNULL,
                        stderr=subprocess.DEVNULL,
                    )
            else:
                from PIL import Image

                pil_frames = [Image.fromarray(arr).convert("RGB") for arr in frames_rgb]
                pil_frames[0].save(
                    path,
                    save_all=True,
                    append_images=pil_frames[1:],
                    duration=duration_ms,
                    loop=0,
                )
            QMessageBox.information(v, v.t('dlg_success'), v.t('dlg_anim_saved', path=path))
            return True
        except (OSError, Exception) as exc:
            QMessageBox.critical(v, v.t('dlg_error'), str(exc))
            return False
