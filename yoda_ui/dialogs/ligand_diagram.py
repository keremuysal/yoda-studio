"""2D Ligand-Protein Interaction Diagram dialog."""
from __future__ import annotations

from PySide6.QtCore import QByteArray, Qt
from PySide6.QtGui import QColor, QImage, QPainter
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtSvgWidgets import QSvgWidget
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QDoubleSpinBox, QFileDialog, QHBoxLayout,
    QLabel, QMessageBox, QPushButton, QVBoxLayout,
)

from yoda_core.interaction_2d import (
    analyze_ligand_interactions, generate_interaction_svg, list_structure_ligands,
)
from ..i18n import TRANSLATIONS


class LigandDiagramDialog(QDialog):
    """Interactive 2D Ligand Interaction Diagram (PoseView style) dialog with
    QSvgWidget rendering and publication-grade SVG / 300 DPI PNG export.
    """

    def __init__(self, parent=None, atoms: list[dict] | None = None, lang: str | None = None, cutoff: float = 4.0):
        super().__init__(parent)
        if atoms is None and parent is not None and hasattr(parent, 'atoms'):
            atoms = parent.atoms
        if lang is None:
            lang = getattr(parent, 'lang', 'en') if parent is not None else 'en'
        self.atoms = list(atoms) if atoms else []
        self.lang = lang if lang in TRANSLATIONS else 'en'
        self.ligands = list_structure_ligands(self.atoms, include_inorganic=True)
        self.svg_content = ""
        self.current_analysis = None

        self.setWindowTitle(self.t('interaction_2d_title'))
        self.resize(960, 760)
        self._setup_ui(cutoff)
        self.refresh_diagram()

    def t(self, key: str, **kwargs) -> str:
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['en']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def _setup_ui(self, cutoff: float):
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        # Top control bar
        top_bar = QHBoxLayout()
        self.lbl_ligand = QLabel(self.t('lbl_select_ligand'))
        self.combo_ligand = QComboBox()
        for lig in self.ligands:
            self.combo_ligand.addItem(lig['label'], userData=lig)
        self.combo_ligand.currentIndexChanged.connect(self.refresh_diagram)
        top_bar.addWidget(self.lbl_ligand)
        top_bar.addWidget(self.combo_ligand, 1)

        self.lbl_cutoff = QLabel(self.t('lbl_pocket_cutoff'))
        self.spin_cutoff = QDoubleSpinBox()
        self.spin_cutoff.setRange(2.5, 6.0)
        self.spin_cutoff.setSingleStep(0.2)
        self.spin_cutoff.setDecimals(1)
        self.spin_cutoff.setValue(float(cutoff))
        self.spin_cutoff.valueChanged.connect(self.refresh_diagram)
        top_bar.addWidget(self.lbl_cutoff)
        top_bar.addWidget(self.spin_cutoff)

        self.chk_dark = QCheckBox(self.t('chk_diagram_dark'))
        self.chk_dark.setChecked(False)
        self.chk_dark.stateChanged.connect(self.refresh_diagram)
        top_bar.addWidget(self.chk_dark)
        lay.addLayout(top_bar)

        # Center SVG Vector Viewport
        self.svg_widget = QSvgWidget(self)
        self.svg_widget.setMinimumSize(760, 560)
        lay.addWidget(self.svg_widget, 1)

        # Bottom Export Bar
        bot_bar = QHBoxLayout()
        bot_bar.addStretch()
        self.btn_save_svg = QPushButton(self.t('btn_save_svg_2d'))
        self.btn_save_svg.clicked.connect(lambda: self.save_svg())
        self.btn_save_png = QPushButton(self.t('btn_save_png_2d'))
        self.btn_save_png.clicked.connect(lambda: self.save_png())
        bot_bar.addWidget(self.btn_save_svg)
        bot_bar.addWidget(self.btn_save_png)
        lay.addLayout(bot_bar)

    def refresh_diagram(self, *_):
        lig_chain, lig_resi, lig_name = None, None, None
        idx = self.combo_ligand.currentIndex()
        if 0 <= idx < len(self.ligands):
            sel = self.ligands[idx]
            lig_chain = sel['chain']
            lig_resi = sel['resi']
            lig_name = sel['res_name']

        cutoff = float(self.spin_cutoff.value())
        dark_mode = bool(self.chk_dark.isChecked())

        self.current_analysis = analyze_ligand_interactions(
            self.atoms,
            ligand_chain=lig_chain,
            ligand_resi=lig_resi,
            ligand_name=lig_name,
            cutoff=cutoff,
        )
        self.svg_content = generate_interaction_svg(
            self.current_analysis,
            cutoff=cutoff,
            width=920,
            height=700,
            dark_mode=dark_mode,
        )
        self.svg_widget.load(QByteArray(self.svg_content.encode('utf-8')))

    def save_svg(self, filepath: str | None = None) -> str | None:
        if not filepath:
            filepath, _ = QFileDialog.getSaveFileName(
                self,
                self.t('btn_save_svg_2d'),
                "ligand_interaction_2d.svg",
                "SVG Vector Graphics (*.svg)",
            )
        if not filepath:
            return None
        if not filepath.lower().endswith(".svg"):
            filepath += ".svg"
        try:
            with open(filepath, "w", encoding="utf-8") as f:
                f.write(self.svg_content)
        except OSError as e:
            QMessageBox.critical(self, self.t('dlg_error'), str(e))
            return None
        return filepath

    def save_png(self, filepath: str | None = None, dpi: int = 300) -> str | None:
        if not filepath:
            filepath, _ = QFileDialog.getSaveFileName(
                self,
                self.t('btn_save_png_2d'),
                "ligand_interaction_2d_300dpi.png",
                "PNG Image (*.png)",
            )
        if not filepath:
            return None
        if not filepath.lower().endswith(".png"):
            filepath += ".png"

        renderer = QSvgRenderer(QByteArray(self.svg_content.encode("utf-8")))
        scale_factor = max(1.0, float(dpi) / 96.0)
        w_px = int(round(920 * scale_factor))
        h_px = int(round(700 * scale_factor))

        image = QImage(w_px, h_px, QImage.Format_ARGB32)
        dpm = int(round(dpi / 0.0254))
        image.setDotsPerMeterX(dpm)
        image.setDotsPerMeterY(dpm)
        image.fill(Qt.white if not self.chk_dark.isChecked() else Qt.black)

        painter = QPainter(image)
        renderer.render(painter)
        painter.end()
        if not image.save(filepath, "PNG"):
            QMessageBox.critical(self, self.t('dlg_error'), f"Could not save PNG:\n{filepath}")
            return None
        return filepath


