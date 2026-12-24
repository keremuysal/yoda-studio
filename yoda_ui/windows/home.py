"""Main launcher (HomeWindow) for Yoda Studio."""
from __future__ import annotations

import os
from PySide6.QtCore import Qt
from PySide6.QtGui import QIcon, QPixmap
from PySide6.QtWidgets import (
    QComboBox, QHBoxLayout, QLabel, QMainWindow, QPushButton, QVBoxLayout, QWidget,
)

from ..i18n import TRANSLATIONS
from ..theme import get_app_icon
from .alignment import AlignmentWindow
from .blast import BlastWindow
from .msa import MSAWindow
from .structural_alignment import StructuralAlignmentWindow
from .viewer import ViewerWindow


class HomeWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.lang = 'en'
        icon_path = get_app_icon()
        if os.path.exists(icon_path):
            self.setWindowIcon(QIcon(icon_path))
        self.setup_ui()
        self.update_language()
        self.resize(800, 750)

    def t(self, key):
        return TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)
        lay.setAlignment(Qt.AlignCenter)
        lay.setSpacing(15)

        icon_path = get_app_icon()
        if os.path.exists(icon_path):
            lbl_img = QLabel()
            lbl_img.setPixmap(QPixmap(icon_path).scaled(200, 200, Qt.KeepAspectRatio, Qt.SmoothTransformation))
            lbl_img.setAlignment(Qt.AlignCenter)
            lay.addWidget(lbl_img)

        self.lbl_title = QLabel()
        self.lbl_title.setObjectName('overviewTitle')
        self.lbl_title.setAlignment(Qt.AlignCenter)
        self.lbl_title.setStyleSheet("font-size: 32px; padding-bottom: 20px;")
        lay.addWidget(self.lbl_title)

        self.btn_viewer = QPushButton()
        self.btn_viewer.setMinimumHeight(55)
        self.btn_viewer.clicked.connect(self.open_viewer)
        lay.addWidget(self.btn_viewer)

        self.btn_str_align = QPushButton()
        self.btn_str_align.setMinimumHeight(55)
        self.btn_str_align.clicked.connect(self.open_str_alignment)
        lay.addWidget(self.btn_str_align)

        self.btn_align = QPushButton()
        self.btn_align.setMinimumHeight(55)
        self.btn_align.clicked.connect(self.open_alignment)
        lay.addWidget(self.btn_align)

        self.btn_msa = QPushButton()
        self.btn_msa.setMinimumHeight(55)
        self.btn_msa.clicked.connect(self.open_msa)
        lay.addWidget(self.btn_msa)

        self.btn_blast = QPushButton()
        self.btn_blast.setMinimumHeight(55)
        self.btn_blast.clicked.connect(self.open_blast)
        lay.addWidget(self.btn_blast)

        lay.addSpacing(20)
        row_lang = QHBoxLayout()
        row_lang.setAlignment(Qt.AlignCenter)
        self.lbl_lang = QLabel()
        self.lbl_lang.setStyleSheet("font-weight: bold; color: #7ee787;")
        self.combo_lang = QComboBox()
        self.combo_lang.addItems(["English (EN)", "Türkçe (TR)"])
        self.combo_lang.currentIndexChanged.connect(self.change_language)
        row_lang.addWidget(self.lbl_lang)
        row_lang.addWidget(self.combo_lang)
        lay.addLayout(row_lang)

    def update_language(self):
        self.setWindowTitle(self.t('app_title'))
        self.lbl_title.setText(self.t('home_welcome'))
        self.btn_viewer.setText(self.t('btn_tool_viewer'))
        self.btn_align.setText(self.t('btn_tool_align'))
        self.btn_str_align.setText(self.t('btn_tool_str_align'))
        self.btn_msa.setText(self.t('btn_tool_msa'))
        self.btn_blast.setText(self.t('btn_tool_blast'))
        self.lbl_lang.setText(self.t('lang_label'))

    def change_language(self, idx):
        self.lang = 'en' if idx == 0 else 'tr'
        self.update_language()

    def open_viewer(self):
        self.viewer = ViewerWindow(self, self.lang)
        self.viewer.showMaximized()
        self.hide()

    def open_str_alignment(self):
        self.str_aligner = StructuralAlignmentWindow(self, self.lang)
        self.str_aligner.showMaximized()
        self.hide()

    def open_alignment(self):
        self.aligner = AlignmentWindow(self, self.lang)
        self.aligner.showMaximized()
        self.hide()

    def open_msa(self):
        self.msa_window = MSAWindow(self, self.lang)
        self.msa_window.showMaximized()
        self.hide()

    def open_blast(self):
        self.blast_window = BlastWindow(self, self.lang)
        self.blast_window.showMaximized()
        self.hide()


