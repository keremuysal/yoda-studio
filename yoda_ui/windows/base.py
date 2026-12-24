"""Shared base QMainWindow with File, Language, and Help menus."""
from __future__ import annotations

import os
from PySide6.QtGui import QAction, QIcon
from PySide6.QtWidgets import QMainWindow, QMessageBox

from ..i18n import TRANSLATIONS
from ..theme import get_app_icon


class BaseAppWindow(QMainWindow):
    def __init__(self, home_window, lang):
        super().__init__()
        self.home_window = home_window
        self.lang = lang
        icon_path = get_app_icon()
        if os.path.exists(icon_path):
            self.setWindowIcon(QIcon(icon_path))
        self.setup_menus()

    def t(self, key, **kwargs):
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def setup_menus(self):
        menubar = self.menuBar()
        self.menu_file = menubar.addMenu("")
        self.act_home = self.menu_file.addAction("")
        self.act_home.triggered.connect(self.go_home)
        self.menu_file.addSeparator()
        self.act_exit = self.menu_file.addAction("")
        self.act_exit.triggered.connect(self.close)

        self.menu_lang = menubar.addMenu("")
        self.act_lang_en = QAction("English (EN)", self)
        self.act_lang_en.setCheckable(True)
        self.act_lang_en.triggered.connect(lambda: self.set_language('en'))
        self.menu_lang.addAction(self.act_lang_en)
        self.act_lang_tr = QAction("Türkçe (TR)", self)
        self.act_lang_tr.setCheckable(True)
        self.act_lang_tr.triggered.connect(lambda: self.set_language('tr'))
        self.menu_lang.addAction(self.act_lang_tr)

        self.menu_help = menubar.addMenu("")
        self.act_about = self.menu_help.addAction("")
        self.act_about.triggered.connect(self.show_about_dialog)

    def set_language(self, lang: str):
        if lang not in TRANSLATIONS:
            return
        self.lang = lang
        if self.home_window is not None and hasattr(self.home_window, 'combo_lang'):
            self.home_window.lang = lang
            self.home_window.combo_lang.blockSignals(True)
            self.home_window.combo_lang.setCurrentIndex(0 if lang == 'en' else 1)
            self.home_window.combo_lang.blockSignals(False)
            self.home_window.update_language()
        if hasattr(self, 'update_language'):
            self.update_language()
        else:
            self.update_base_language()

    def update_base_language(self):
        self.menu_file.setTitle(self.t('menu_file'))
        self.act_home.setText(self.t('menu_home'))
        self.act_exit.setText(self.t('menu_exit'))
        self.menu_lang.setTitle("🌐 Language" if self.lang == 'en' else "🌐 Dil")
        self.act_lang_en.setChecked(self.lang == 'en')
        self.act_lang_tr.setChecked(self.lang == 'tr')
        self.menu_help.setTitle(self.t('menu_help'))
        self.act_about.setText(self.t('menu_about'))

    def show_about_dialog(self):
        QMessageBox.about(self, self.t('about_title'), self.t('about_text'))

    def go_home(self):
        if self.home_window is not None:
            self.home_window.showMaximized()
        self.close()


