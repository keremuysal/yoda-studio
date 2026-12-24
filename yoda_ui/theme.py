"""Dark theme stylesheet, color helpers, and application icon resolution."""
from __future__ import annotations

import colorsys
import os
import sys

import numpy as np

DARK_THEME_CSS = """
    QMainWindow { background-color: #09111f; }
    QWidget { background-color: #111827; color: #e5eefc; font-family: 'Segoe UI', sans-serif; font-size: 13px; }
    QGroupBox { background-color: rgba(255, 255, 255, 0.03); border: 1px solid #253246; border-radius: 14px; margin-top: 12px; padding: 14px 12px 12px 12px; font-weight: 700; color: #8de5b8; }
    QGroupBox::title { subcontrol-origin: margin; left: 12px; padding: 0 4px; }
    QLabel#overviewTitle { font-size: 22px; font-weight: 800; color: #f8fafc; padding-bottom: 2px; }
    QLabel#overviewSubtitle { color: #a7b5c9; padding-bottom: 4px; }
    QLineEdit, QTextEdit { background-color: #0f172a; border: 1px solid #314158; border-radius: 10px; padding: 8px 10px; color: #f8fafc; }
    QPushButton { background-color: #152238; border: 1px solid #314158; border-radius: 10px; padding: 10px; font-weight: 700; color: #eef6ff; font-size: 14px; }
    QPushButton:hover { background-color: #1d2d49; border-color: #8de5b8; }
    QPushButton:pressed { background-color: #0f172a; }
    QPushButton:disabled { background-color: #0d1524; color: #52637a; border-color: #1e293b; }
    QComboBox { background-color: #0f172a; border: 1px solid #314158; border-radius: 10px; padding: 8px 10px; }
    QComboBox::drop-down { border: none; width: 24px; }
    QCheckBox { spacing: 8px; background-color: transparent; margin-left: 4px; }
    QSlider::groove:horizontal { height: 5px; background: #273244; border-radius: 2px; }
    QSlider::handle:horizontal { background: #8de5b8; width: 16px; margin: -6px 0; border-radius: 8px; }
    QScrollArea { border: none; background: transparent; }
    QSplitter::handle { background: #253246; width: 2px; }
    QTableWidget { background-color: #0f172a; border: 1px solid #314158; border-radius: 8px; gridline-color: #1e293b; color: #e5eefc; font-size: 12px; }
    QTableWidget::item { padding: 4px 6px; }
    QTableWidget::item:selected { background-color: #1e3a5f; color: #f8fafc; }
    QHeaderView::section { background-color: #152238; color: #8de5b8; font-weight: 700; padding: 5px; border: 1px solid #253246; }
    QTabWidget::pane { border: 1px solid #253246; border-radius: 8px; background-color: #111827; }
    QTabBar::tab { background-color: #0f172a; color: #94a3b8; border: 1px solid #253246; border-bottom: none; border-top-left-radius: 8px; border-top-right-radius: 8px; padding: 7px 10px; font-weight: 600; font-size: 12px; }
    QTabBar::tab:selected { background-color: #152238; color: #8de5b8; border-color: #8de5b8; }
    QTabBar::tab:hover { background-color: #1d2d49; color: #e5eefc; }
    QMenuBar { background-color: #09111f; color: #e5eefc; border-bottom: 1px solid #253246; padding: 4px; }
    QMenuBar::item:selected { background-color: #1d2d49; border-radius: 4px; }
    QMenu { background-color: #111827; border: 1px solid #314158; color: #e5eefc; }
    QMenu::item:selected { background-color: #1d2d49; color: #8de5b8; }
    QTextBrowser { background-color: #0f172a; border: 1px solid #314158; border-radius: 10px; padding: 12px; font-family: 'Consolas', monospace; font-size: 13px; color: #e5eefc; }
    QSpinBox, QDoubleSpinBox { background-color: #0f172a; border: 1px solid #314158; border-radius: 6px; padding: 4px 6px; color: #f8fafc; font-weight: bold; }
"""


def get_app_icon() -> str:
    """Resolve the path to ``yoda.png`` or ``yoda.ico`` across source and PyInstaller layouts."""
    if getattr(sys, 'frozen', False):
        base_paths = [getattr(sys, '_MEIPASS', ''), os.path.dirname(sys.executable)]
    else:
        pkg_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        base_paths = [pkg_root, os.getcwd()]

    for base in base_paths:
        if not base:
            continue
        for fname in ("yoda.png", "yoda.ico"):
            candidate = os.path.join(base, fname)
            if os.path.exists(candidate):
                return candidate
    return ""


def adjust_saturation(rgb, factor: float):
    """Scale HSV saturation of an RGB triple in ``[0, 1]``."""
    h, s, v = colorsys.rgb_to_hsv(*rgb)
    return colorsys.hsv_to_rgb(h, float(np.clip(s * factor, 0.0, 1.0)), v)
