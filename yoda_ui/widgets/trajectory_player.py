"""Trajectory and multi-model NMR playback control bar."""
from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QHBoxLayout, QLabel, QPushButton, QSlider, QVBoxLayout, QWidget


class TrajectoryPlayerBar(QWidget):
    """Modern playback control bar for MD trajectories and NMR multi-model ensembles."""
    def __init__(self, viewer, parent=None):
        super().__init__(parent)
        self.viewer = viewer
        self.setObjectName("TrajectoryPlayerBar")
        self.setFixedHeight(76)
        self.setup_ui()

    def setup_ui(self):
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(12, 6, 12, 6)
        main_layout.setSpacing(4)

        # Row 1: Timeline Scrubber + Frame / RMSD Info
        row_scrub = QHBoxLayout()
        row_scrub.setSpacing(10)
        self.slider_scrubber = QSlider(Qt.Horizontal)
        self.slider_scrubber.setRange(0, 0)
        self.slider_scrubber.setValue(0)
        self.slider_scrubber.setEnabled(False)
        self.slider_scrubber.setToolTip("Timeline Scrubber (Kare Zaman Çubuğu)")
        self.slider_scrubber.valueChanged.connect(self.viewer.on_scrubber_changed)

        self.lbl_info = QLabel("Single Model")
        self.lbl_info.setStyleSheet("color: #38bdf8; font-family: monospace; font-size: 11px; font-weight: bold;")
        self.lbl_info.setMinimumWidth(180)
        self.lbl_info.setAlignment(Qt.AlignRight | Qt.AlignVCenter)

        row_scrub.addWidget(self.slider_scrubber, 1)
        row_scrub.addWidget(self.lbl_info, 0)
        main_layout.addLayout(row_scrub)

        # Row 2: Playback Buttons + Loop + FPS Slider
        row_ctrl = QHBoxLayout()
        row_ctrl.setSpacing(8)

        self.btn_rewind = QPushButton("⏮")
        self.btn_rewind.setToolTip("Başa Sar / Rewind")
        self.btn_rewind.setFixedWidth(38)
        self.btn_rewind.setEnabled(False)
        self.btn_rewind.clicked.connect(self.viewer.on_traj_rewind)

        self.btn_step_back = QPushButton("◀")
        self.btn_step_back.setToolTip("Önceki Kare / Previous Frame")
        self.btn_step_back.setFixedWidth(32)
        self.btn_step_back.setEnabled(False)
        self.btn_step_back.clicked.connect(self.viewer.on_traj_prev_frame)

        self.btn_play = QPushButton("▶")
        self.btn_play.setToolTip("Oynat / Play")
        self.btn_play.setFixedWidth(42)
        self.btn_play.setEnabled(False)
        self.btn_play.clicked.connect(self.viewer.toggle_traj_play)

        self.btn_step_fwd = QPushButton("▸|")
        self.btn_step_fwd.setToolTip("Sonraki Kare / Next Frame")
        self.btn_step_fwd.setFixedWidth(32)
        self.btn_step_fwd.setEnabled(False)
        self.btn_step_fwd.clicked.connect(self.viewer.on_traj_next_frame)

        self.btn_end = QPushButton("⏭")
        self.btn_end.setToolTip("Son Kare / End")
        self.btn_end.setFixedWidth(38)
        self.btn_end.setEnabled(False)
        self.btn_end.clicked.connect(self.viewer.on_traj_end)

        self.btn_loop = QPushButton("🔁")
        self.btn_loop.setCheckable(True)
        self.btn_loop.setChecked(True)
        self.btn_loop.setToolTip("Döngü Açık/Kapalı (Loop On/Off)")
        self.btn_loop.setFixedWidth(38)
        self.btn_loop.setEnabled(False)

        row_ctrl.addWidget(self.btn_rewind)
        row_ctrl.addWidget(self.btn_step_back)
        row_ctrl.addWidget(self.btn_play)
        row_ctrl.addWidget(self.btn_step_fwd)
        row_ctrl.addWidget(self.btn_end)
        row_ctrl.addWidget(self.btn_loop)

        row_ctrl.addSpacing(16)

        self.lbl_fps_title = QLabel("FPS:")
        self.lbl_fps_title.setStyleSheet("color: #94a3b8; font-size: 11px;")
        self.slider_fps = QSlider(Qt.Horizontal)
        self.slider_fps.setRange(1, 60)
        self.slider_fps.setValue(30)
        self.slider_fps.setFixedWidth(90)
        self.slider_fps.setEnabled(False)
        self.slider_fps.valueChanged.connect(self.viewer.on_traj_fps_changed)

        self.lbl_fps_val = QLabel("30")
        self.lbl_fps_val.setStyleSheet("color: #f8fafc; font-family: monospace; font-size: 11px; font-weight: bold;")
        self.lbl_fps_val.setFixedWidth(24)

        row_ctrl.addWidget(self.lbl_fps_title)
        row_ctrl.addWidget(self.slider_fps)
        row_ctrl.addWidget(self.lbl_fps_val)

        row_ctrl.addSpacing(16)
        self.btn_morph = QPushButton("🌀 Morph")
        self.btn_morph.setToolTip("Conformational Morphing Wizard (Konformasyonel Geçiş Sihirbazı)")
        self.btn_morph.setStyleSheet("background-color: #0284c7; color: #ffffff; font-weight: bold; padding: 4px 10px;")
        self.btn_morph.clicked.connect(self.viewer.open_morph_dialog)
        row_ctrl.addWidget(self.btn_morph)

        self.btn_analyze = QPushButton("📊 Analyze")
        self.btn_analyze.setToolTip("Trajectory Analysis (RMSD / Rg / RMSF / Pairwise)")
        self.btn_analyze.setEnabled(False)
        self.btn_analyze.clicked.connect(self.viewer.open_trajectory_analysis)
        row_ctrl.addWidget(self.btn_analyze)

        self.btn_export_anim = QPushButton("🎞️ GIF/MP4")
        self.btn_export_anim.setToolTip("Export Trajectory Animation (GIF / MP4)")
        self.btn_export_anim.setEnabled(False)
        self.btn_export_anim.clicked.connect(lambda: self.viewer.export_animation())
        row_ctrl.addWidget(self.btn_export_anim)

        row_ctrl.addStretch()

        self.setStyleSheet("""
            QWidget#TrajectoryPlayerBar {
                background: #0d1117;
                border-top: 1px solid #1f2937;
                border-bottom: 1px solid #1f2937;
            }
            QPushButton {
                background-color: #1e293b;
                color: #f8fafc;
                border: 1px solid #334155;
                border-radius: 5px;
                padding: 4px 6px;
                font-size: 12px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #334155;
                border-color: #38bdf8;
            }
            QPushButton:checked {
                background-color: #0284c7;
                border-color: #38bdf8;
                color: #ffffff;
            }
            QPushButton:disabled {
                background-color: #111827;
                border-color: #1f2937;
                color: #4b5563;
            }
            QSlider::groove:horizontal {
                height: 5px;
                background: #1e293b;
                border-radius: 2px;
                border: 1px solid #334155;
            }
            QSlider::sub-page:horizontal {
                background: #38bdf8;
                border-radius: 2px;
            }
            QSlider::handle:horizontal {
                background: #f8fafc;
                border: 2px solid #0284c7;
                width: 12px;
                margin-top: -4px;
                margin-bottom: -4px;
                border-radius: 6px;
            }
            QSlider::handle:horizontal:hover {
                background: #38bdf8;
            }
            QSlider:disabled {
                opacity: 0.5;
            }
        """)
        main_layout.addLayout(row_ctrl)

    def update_language(self, lang: str):
        tr = (lang == 'tr')
        self.btn_rewind.setToolTip("Başa Sar" if tr else "Rewind")
        self.btn_step_back.setToolTip("Önceki Kare" if tr else "Previous Frame")
        if hasattr(self.viewer, 'traj_timer') and self.viewer.traj_timer.isActive():
            self.btn_play.setText("⏸")
            self.btn_play.setToolTip("Duraklat" if tr else "Pause")
        else:
            self.btn_play.setText("▶")
            self.btn_play.setToolTip("Oynat" if tr else "Play")
        self.btn_step_fwd.setToolTip("Sonraki Kare" if tr else "Next Frame")
        self.btn_end.setToolTip("Son Kare" if tr else "End")
        self.btn_loop.setToolTip("Döngü Açık/Kapalı" if tr else "Loop On/Off")
        self.lbl_fps_title.setText("FPS:")
        if hasattr(self.viewer, 'trajectory') and self.viewer.trajectory and self.viewer.trajectory.n_frames > 1:
            k = self.viewer.current_frame + 1
            total = self.viewer.trajectory.n_frames
            rmsd = self.viewer.trajectory.get_rmsd(self.viewer.current_frame)
            self.lbl_info.setText(f"Kare: {k}/{total} | RMSD: {rmsd:.2f} Å" if tr else f"Frame: {k}/{total} | RMSD: {rmsd:.2f} Å")
        else:
            self.lbl_info.setText("Tek Model" if tr else "Single Model")


