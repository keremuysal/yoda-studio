"""Interactive Trajectory Analysis Dialog using pure PySide6 QPainter (zero matplotlib)."""
from __future__ import annotations

import csv
import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPainterPath, QPen
from PySide6.QtWidgets import (
    QCheckBox, QDialog, QFileDialog, QHBoxLayout, QLabel, QMessageBox,
    QPushButton, QSpinBox, QTabWidget, QVBoxLayout, QWidget,
)

from yoda_core.trajectory import (
    Trajectory,
    compute_frame_rmsd,
    compute_pairwise_rmsd,
    compute_radius_of_gyration,
    compute_rmsf,
)
from ..i18n import translate


def _heatmap_color(val_norm: float) -> QColor:
    """Map normalized value in [0, 1] to a viridis-inspired RGB color."""
    v = max(0.0, min(1.0, float(val_norm)))
    stops = (
        (0.00, (15, 23, 42)),
        (0.25, (30, 64, 175)),
        (0.50, (14, 165, 233)),
        (0.75, (74, 222, 128)),
        (1.00, (250, 204, 21)),
    )
    for idx in range(len(stops) - 1):
        t0, c0 = stops[idx]
        t1, c1 = stops[idx + 1]
        if v <= t1:
            f = (v - t0) / max(1e-9, t1 - t0)
            r = int(round(c0[0] + f * (c1[0] - c0[0])))
            g = int(round(c0[1] + f * (c1[1] - c0[1])))
            b = int(round(c0[2] + f * (c1[2] - c0[2])))
            return QColor(r, g, b)
    return QColor(250, 204, 21)


class LinePlotWidget(QWidget):
    """Pure QPainter 1D line plot with grid, axes, stats summary, and click-to-select."""

    point_clicked = Signal(int)

    def __init__(
        self,
        title: str = "",
        x_label: str = "Frame",
        y_label: str = "Value",
        line_color: str = "#38bdf8",
        parent=None,
    ):
        super().__init__(parent)
        self.title = title
        self.x_label = x_label
        self.y_label = y_label
        self.line_color = QColor(line_color)
        self.x_values = np.zeros(0, dtype=np.float64)
        self.y_values = np.zeros(0, dtype=np.float64)
        self.highlight_index: int | None = None
        self.setMinimumSize(460, 260)

    def set_data(self, y_values, x_values=None):
        self.y_values = np.asarray(y_values, dtype=np.float64).ravel()
        if x_values is None:
            self.x_values = np.arange(1, len(self.y_values) + 1, dtype=np.float64)
        else:
            self.x_values = np.asarray(x_values, dtype=np.float64).ravel()
        self.update()

    def _plot_rect(self) -> QRectF:
        return QRectF(62.0, 34.0, max(40.0, self.width() - 86.0), max(40.0, self.height() - 78.0))

    def mousePressEvent(self, event):
        if len(self.y_values) > 0:
            rect = self._plot_rect()
            pos = event.position()
            if rect.contains(pos):
                frac = (pos.x() - rect.left()) / max(1.0, rect.width())
                idx = int(round(frac * (len(self.y_values) - 1)))
                idx = max(0, min(len(self.y_values) - 1, idx))
                self.highlight_index = idx
                self.point_clicked.emit(idx)
                self.update()
        super().mousePressEvent(event)

    def paintEvent(self, _event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.fillRect(self.rect(), QColor("#0d1117"))

        rect = self._plot_rect()
        painter.fillRect(rect, QColor("#111827"))
        painter.setPen(QPen(QColor("#334155"), 1.0))
        painter.drawRect(rect)

        # Title
        title_font = QFont()
        title_font.setBold(True)
        title_font.setPointSize(10)
        painter.setFont(title_font)
        painter.setPen(QColor("#f8fafc"))
        painter.drawText(QRectF(rect.left(), 6.0, rect.width(), 22.0), Qt.AlignLeft | Qt.AlignVCenter, self.title)

        n = len(self.y_values)
        if n == 0:
            painter.setPen(QColor("#94a3b8"))
            painter.drawText(rect, Qt.AlignCenter, "No data")
            painter.end()
            return

        y_min = float(np.min(self.y_values))
        y_max = float(np.max(self.y_values))
        if abs(y_max - y_min) < 1e-6:
            y_min = max(0.0, y_min - 0.5)
            y_max = y_max + 0.5
        else:
            pad = 0.08 * (y_max - y_min)
            y_min = max(0.0, y_min - pad) if y_min >= 0.0 else (y_min - pad)
            y_max = y_max + pad

        axis_font = QFont()
        axis_font.setPointSize(8)
        painter.setFont(axis_font)

        # Horizontal grid & Y ticks
        n_ticks = 4
        for t in range(n_ticks + 1):
            frac = t / n_ticks
            y_px = rect.bottom() - frac * rect.height()
            val = y_min + frac * (y_max - y_min)
            painter.setPen(QPen(QColor("#1f2937"), 1.0, Qt.DashLine))
            painter.drawLine(QPointF(rect.left(), y_px), QPointF(rect.right(), y_px))
            painter.setPen(QColor("#94a3b8"))
            painter.drawText(QRectF(4.0, y_px - 8.0, rect.left() - 10.0, 16.0), Qt.AlignRight | Qt.AlignVCenter, f"{val:.2f}")

        # X ticks
        x_ticks = min(5, n)
        for t in range(x_ticks):
            idx = int(round(t * (n - 1) / max(1, x_ticks - 1))) if x_ticks > 1 else 0
            x_px = rect.left() + (idx / max(1, n - 1)) * rect.width() if n > 1 else rect.center().x()
            painter.setPen(QPen(QColor("#1f2937"), 1.0, Qt.DashLine))
            painter.drawLine(QPointF(x_px, rect.top()), QPointF(x_px, rect.bottom()))
            painter.setPen(QColor("#94a3b8"))
            lbl = f"{int(round(self.x_values[idx]))}"
            painter.drawText(QRectF(x_px - 24.0, rect.bottom() + 4.0, 48.0, 16.0), Qt.AlignCenter, lbl)

        # Curve
        path = QPainterPath()
        pts: list[QPointF] = []
        for i, yv in enumerate(self.y_values):
            x_px = rect.left() + (i / max(1, n - 1)) * rect.width() if n > 1 else rect.center().x()
            y_px = rect.bottom() - ((yv - y_min) / max(1e-9, y_max - y_min)) * rect.height()
            p = QPointF(x_px, y_px)
            pts.append(p)
            if i == 0:
                path.moveTo(p)
            else:
                path.lineTo(p)

        painter.setPen(QPen(self.line_color, 2.0))
        painter.drawPath(path)

        # Highlight marker
        if self.highlight_index is not None and 0 <= self.highlight_index < len(pts):
            hp = pts[self.highlight_index]
            painter.setPen(QPen(QColor("#facc15"), 1.5, Qt.DashLine))
            painter.drawLine(QPointF(hp.x(), rect.top()), QPointF(hp.x(), rect.bottom()))
            painter.setBrush(QColor("#facc15"))
            painter.setPen(QPen(QColor("#0f172a"), 1.0))
            painter.drawEllipse(hp, 4.5, 4.5)

        # Stats summary in top-right
        mean_v = float(np.mean(self.y_values))
        max_v = float(np.max(self.y_values))
        min_v = float(np.min(self.y_values))
        painter.setPen(QColor("#cbd5e1"))
        stats = f"min={min_v:.2f}  mean={mean_v:.2f}  max={max_v:.2f}"
        painter.drawText(QRectF(rect.left(), 6.0, rect.width(), 22.0), Qt.AlignRight | Qt.AlignVCenter, stats)

        # Axis labels
        painter.setPen(QColor("#94a3b8"))
        painter.drawText(QRectF(rect.left(), rect.bottom() + 20.0, rect.width(), 18.0), Qt.AlignCenter, self.x_label)
        painter.save()
        painter.translate(14.0, rect.center().y())
        painter.rotate(-90.0)
        painter.drawText(QRectF(-rect.height() / 2.0, -10.0, rect.height(), 20.0), Qt.AlignCenter, self.y_label)
        painter.restore()
        painter.end()


class HeatmapPlotWidget(QWidget):
    """Pure QPainter 2D pairwise RMSD heatmap with color bar."""

    def __init__(self, title: str = "Pairwise RMSD (Å)", parent=None):
        super().__init__(parent)
        self.title = title
        self.matrix = np.zeros((0, 0), dtype=np.float64)
        self.setMinimumSize(460, 260)

    def set_matrix(self, matrix):
        self.matrix = np.asarray(matrix, dtype=np.float64)
        self.update()

    def paintEvent(self, _event):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.fillRect(self.rect(), QColor("#0d1117"))

        title_font = QFont()
        title_font.setBold(True)
        title_font.setPointSize(10)
        painter.setFont(title_font)
        painter.setPen(QColor("#f8fafc"))
        painter.drawText(QRectF(52.0, 6.0, max(40.0, self.width() - 120.0), 22.0), Qt.AlignLeft | Qt.AlignVCenter, self.title)

        if self.matrix.ndim != 2 or self.matrix.shape[0] == 0:
            painter.setPen(QColor("#94a3b8"))
            painter.drawText(self.rect(), Qt.AlignCenter, "No data")
            painter.end()
            return

        k = self.matrix.shape[0]
        vmax = float(np.max(self.matrix))
        if vmax <= 1e-9:
            vmax = 1.0

        avail_w = max(60.0, self.width() - 140.0)
        avail_h = max(60.0, self.height() - 80.0)
        side = min(avail_w, avail_h)
        left = 56.0
        top = 34.0
        plot_rect = QRectF(left, top, side, side)

        img = QImage(k, k, QImage.Format_RGB32)
        for i in range(k):
            for j in range(k):
                c = _heatmap_color(self.matrix[i, j] / vmax)
                img.setPixelColor(j, i, c)
        painter.drawImage(plot_rect, img)
        painter.setPen(QPen(QColor("#334155"), 1.0))
        painter.drawRect(plot_rect)

        # Colorbar
        bar_rect = QRectF(plot_rect.right() + 18.0, top, 16.0, side)
        bar_img = QImage(1, 64, QImage.Format_RGB32)
        for row in range(64):
            val = 1.0 - row / 63.0
            bar_img.setPixelColor(0, row, _heatmap_color(val))
        painter.drawImage(bar_rect, bar_img)
        painter.drawRect(bar_rect)

        axis_font = QFont()
        axis_font.setPointSize(8)
        painter.setFont(axis_font)
        painter.setPen(QColor("#94a3b8"))
        painter.drawText(QRectF(bar_rect.right() + 6.0, top - 4.0, 56.0, 16.0), Qt.AlignLeft | Qt.AlignVCenter, f"{vmax:.2f} Å")
        painter.drawText(QRectF(bar_rect.right() + 6.0, top + side / 2.0 - 8.0, 56.0, 16.0), Qt.AlignLeft | Qt.AlignVCenter, f"{vmax / 2.0:.2f} Å")
        painter.drawText(QRectF(bar_rect.right() + 6.0, plot_rect.bottom() - 12.0, 56.0, 16.0), Qt.AlignLeft | Qt.AlignVCenter, "0.00 Å")

        painter.drawText(QRectF(plot_rect.left(), plot_rect.bottom() + 6.0, plot_rect.width(), 16.0), Qt.AlignCenter, f"Frame (1..{k})")
        painter.end()


class TrajectoryAnalysisDialog(QDialog):
    """Interactive Trajectory Analysis Dialog (RMSD, Rg, RMSF, Pairwise RMSD Heatmap)."""

    frame_selected = Signal(int)

    def __init__(self, trajectory: Trajectory, lang: str = "en", parent=None):
        super().__init__(parent)
        self.trajectory = trajectory
        self.lang = lang
        self.rmsd_values = np.zeros(0, dtype=np.float32)
        self.rg_values = np.zeros(0, dtype=np.float32)
        self.rmsf_values = np.zeros(0, dtype=np.float32)
        self.pairwise_matrix = np.zeros((0, 0), dtype=np.float32)
        self.resize(760, 520)
        self._setup_ui()
        self.recompute()

    def t(self, key: str, **kwargs) -> str:
        return translate(self.lang, key, **kwargs)

    def _setup_ui(self):
        self.setWindowTitle(self.t("traj_analysis_title"))
        lay = QVBoxLayout(self)

        # Controls row
        ctrl = QHBoxLayout()
        self.chk_align = QCheckBox(self.t("traj_analysis_align"))
        self.chk_align.setChecked(True)
        self.chk_align.toggled.connect(self.recompute)
        ctrl.addWidget(self.chk_align)

        self.lbl_ref = QLabel(self.t("traj_analysis_ref_frame"))
        ctrl.addWidget(self.lbl_ref)
        self.spin_ref = QSpinBox()
        self.spin_ref.setRange(1, max(1, self.trajectory.n_frames))
        self.spin_ref.setValue(1)
        self.spin_ref.valueChanged.connect(self.recompute)
        ctrl.addWidget(self.spin_ref)

        ctrl.addStretch()
        self.btn_export_csv = QPushButton(self.t("btn_export_csv"))
        self.btn_export_csv.clicked.connect(self.export_csv)
        ctrl.addWidget(self.btn_export_csv)
        lay.addLayout(ctrl)

        # Tabs
        self.tabs = QTabWidget(self)
        self.plot_rmsd = LinePlotWidget(
            title=self.t("traj_plot_rmsd"),
            x_label=self.t("traj_axis_frame"),
            y_label="RMSD (Å)",
            line_color="#38bdf8",
        )
        self.plot_rg = LinePlotWidget(
            title=self.t("traj_plot_rg"),
            x_label=self.t("traj_axis_frame"),
            y_label="Rg (Å)",
            line_color="#4ade80",
        )
        self.plot_rmsf = LinePlotWidget(
            title=self.t("traj_plot_rmsf"),
            x_label=self.t("traj_axis_atom"),
            y_label="RMSF (Å)",
            line_color="#f59e0b",
        )
        self.plot_pairwise = HeatmapPlotWidget(title=self.t("traj_plot_pairwise"))

        self.plot_rmsd.point_clicked.connect(self.frame_selected.emit)
        self.plot_rg.point_clicked.connect(self.frame_selected.emit)

        self.tabs.addTab(self.plot_rmsd, "RMSD")
        self.tabs.addTab(self.plot_rg, "Rg")
        self.tabs.addTab(self.plot_rmsf, "RMSF")
        self.tabs.addTab(self.plot_pairwise, self.t("traj_tab_pairwise"))
        lay.addWidget(self.tabs, 1)

        self.lbl_summary = QLabel()
        self.lbl_summary.setStyleSheet("color: #94a3b8; font-size: 11px;")
        lay.addWidget(self.lbl_summary)

    def recompute(self, *_):
        align = self.chk_align.isChecked()
        ref_idx = max(0, min(self.trajectory.n_frames - 1, self.spin_ref.value() - 1))
        coords = self.trajectory.coords
        ca_idx = self.trajectory.ca_indices

        self.rmsd_values = compute_frame_rmsd(coords, ca_indices=ca_idx, ref_frame=ref_idx, align=align)
        self.rg_values = compute_radius_of_gyration(coords)
        self.rmsf_values = compute_rmsf(coords, align=align, ca_indices=ca_idx, ref_frame=ref_idx)
        self.pairwise_matrix = compute_pairwise_rmsd(coords, ca_indices=ca_idx, align=align)

        self.plot_rmsd.set_data(self.rmsd_values)
        self.plot_rg.set_data(self.rg_values)
        self.plot_rmsf.set_data(self.rmsf_values)
        self.plot_pairwise.set_matrix(self.pairwise_matrix)

        max_rmsd = float(np.max(self.rmsd_values)) if len(self.rmsd_values) else 0.0
        mean_rg = float(np.mean(self.rg_values)) if len(self.rg_values) else 0.0
        max_rmsf = float(np.max(self.rmsf_values)) if len(self.rmsf_values) else 0.0
        self.lbl_summary.setText(
            f"Frames: {self.trajectory.n_frames} | Atoms: {self.trajectory.n_atoms} | "
            f"Max RMSD: {max_rmsd:.2f} Å | Mean Rg: {mean_rg:.2f} Å | Max RMSF: {max_rmsf:.2f} Å"
        )

    def export_csv(self, path: str | None = None):
        if not path:
            path, _ = QFileDialog.getSaveFileName(
                self, self.t("btn_export_csv"), "trajectory_metrics.csv", "CSV (*.csv)"
            )
        if not path:
            return False
        try:
            with open(path, "w", encoding="utf-8", newline="") as f:
                w = csv.writer(f)
                w.writerow(["Frame", "RMSD_A", "Rg_A"])
                for idx in range(len(self.rmsd_values)):
                    rg_v = float(self.rg_values[idx]) if idx < len(self.rg_values) else 0.0
                    w.writerow([idx + 1, f"{float(self.rmsd_values[idx]):.4f}", f"{rg_v:.4f}"])
            return True
        except OSError as exc:
            QMessageBox.critical(self, self.t("dlg_error"), str(exc))
            return False
