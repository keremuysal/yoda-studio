"""SMILES-to-3D ligand generation dialog."""
from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QDialog, QHBoxLayout, QLabel, QLineEdit, QMessageBox,
    QPushButton, QVBoxLayout,
)

from yoda_core.smiles_builder import (
    SMILES_TEMPLATES, SMILESParseError, build_ligand_from_smiles,
)
from ..i18n import TRANSLATIONS


class SmilesInputDialog(QDialog):
    """Dialog for inputting or selecting a SMILES string and generating an optimized 3D ligand."""

    def __init__(self, parent=None, lang: str | None = None, has_protein: bool = False):
        super().__init__(parent)
        self.parent_viewer = parent
        if lang is None:
            lang = getattr(parent, 'lang', 'tr') if parent is not None else 'tr'
        self.lang = lang if lang in TRANSLATIONS else 'tr'
        self.has_protein = has_protein
        self.generated_atoms = []

        self.setWindowTitle(self.t('smiles_dialog_title'))
        self.setMinimumWidth(560)
        self._setup_ui()

    def t(self, key: str, **kwargs) -> str:
        text = TRANSLATIONS.get(self.lang, TRANSLATIONS['tr']).get(key, key)
        return text.format(**kwargs) if kwargs else text

    def _setup_ui(self):
        lay = QVBoxLayout(self)
        lay.setSpacing(12)
        lay.setContentsMargins(16, 16, 16, 16)

        # Template dropdown
        lbl_temp = QLabel(f"<b>{self.t('smiles_lbl_template')}</b>")
        lay.addWidget(lbl_temp)

        self.combo_template = QComboBox()
        self.combo_template.addItem(self.t('smiles_template_custom'), userData="")
        for name, smi in SMILES_TEMPLATES.items():
            self.combo_template.addItem(f"{name} ({smi})", userData=smi)
        self.combo_template.currentIndexChanged.connect(self._on_template_changed)
        lay.addWidget(self.combo_template)

        # SMILES Input
        lbl_smi = QLabel(f"<b>{self.t('smiles_lbl_input')}</b>")
        lay.addWidget(lbl_smi)

        self.txt_smiles = QLineEdit()
        self.txt_smiles.setPlaceholderText(self.t('smiles_placeholder'))
        self.txt_smiles.setText(SMILES_TEMPLATES.get('Aspirin', 'CC(=O)Oc1ccccc1C(=O)O'))
        self.combo_template.setCurrentIndex(1)  # Default Aspirin
        lay.addWidget(self.txt_smiles)

        # Name and placement options
        row_opt = QHBoxLayout()
        lbl_name = QLabel(f"<b>{self.t('smiles_lbl_name')}</b>")
        row_opt.addWidget(lbl_name)
        self.txt_name = QLineEdit("ASP")
        self.txt_name.setMaximumWidth(80)
        row_opt.addWidget(self.txt_name)
        row_opt.addStretch()
        lay.addLayout(row_opt)

        self.chk_place_protein = QCheckBox(
            self.t('smiles_place_protein') if self.has_protein else self.t('smiles_place_origin')
        )
        self.chk_place_protein.setChecked(True)
        lay.addWidget(self.chk_place_protein)

        # Action Buttons
        row_btn = QHBoxLayout()
        row_btn.addStretch()
        cancel_txt = "İptal" if self.lang == 'tr' else "Cancel"
        self.btn_cancel = QPushButton(cancel_txt)
        self.btn_cancel.clicked.connect(self.reject)
        row_btn.addWidget(self.btn_cancel)

        self.btn_generate = QPushButton(self.t('btn_generate_3d'))
        self.btn_generate.setDefault(True)
        self.btn_generate.clicked.connect(self.generate_molecule)
        row_btn.addWidget(self.btn_generate)
        lay.addLayout(row_btn)

    def _on_template_changed(self, idx: int):
        smi = self.combo_template.currentData()
        if smi:
            self.txt_smiles.setText(smi)
            text = self.combo_template.currentText().split(' ')[0]
            code_map = {'Aspirin': 'ASP', 'Kafein': 'CAF', 'Parasetamol': 'TYL', 'İbuprofen': 'IBU', 'ATP': 'ATP', 'Benzen': 'BNZ', 'Bütan': 'BUT'}
            self.txt_name.setText(code_map.get(text, 'LIG'))

    def generate_molecule(self):
        smiles = self.txt_smiles.text().strip()
        if not smiles:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('smiles_err_empty'))
            return

        res_name = self.txt_name.text().strip() or "LIG"
        center = None
        if self.chk_place_protein.isChecked() and self.has_protein and self.parent_viewer is not None:
            if self.parent_viewer.selected_indices and len(self.parent_viewer.selected_indices) > 0:
                coords = np.array([
                    [self.parent_viewer.atoms[i]['x'], self.parent_viewer.atoms[i]['y'], self.parent_viewer.atoms[i]['z']]
                    for i in self.parent_viewer.selected_indices if i < len(self.parent_viewer.atoms)
                ])
                if len(coords) > 0:
                    center = np.mean(coords, axis=0)
            if center is None and self.parent_viewer.atoms:
                coords = np.array([[a['x'], a['y'], a['z']] for a in self.parent_viewer.atoms])
                center = np.mean(coords, axis=0)

        try:
            atoms = build_ligand_from_smiles(smiles, res_name=res_name, center=center)
        except SMILESParseError as e:
            QMessageBox.warning(self, self.t('smiles_err_title'), f"SMILES Ayrıştırma Hatası:\n{e}")
            return
        except Exception as e:
            QMessageBox.warning(self, self.t('smiles_err_title'), f"3B Model Üretim Hatası:\n{e}")
            return

        self.generated_atoms = atoms
        self.accept()


