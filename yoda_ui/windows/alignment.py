"""Pairwise Sequence Alignment window."""
from __future__ import annotations

import html as _html
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox, QDoubleSpinBox, QGroupBox, QHBoxLayout, QLabel, QMessageBox,
    QPushButton, QSplitter, QTextBrowser, QTextEdit, QVBoxLayout, QWidget,
)

from yoda_core.alignment import SequenceAligner, format_alignment_blocks, parse_fasta
from ..i18n import TRANSLATIONS
from .base import BaseAppWindow


class AlignmentWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.setup_ui()
        self.update_language()

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        main_layout = QHBoxLayout(central)
        main_layout.setContentsMargins(0, 0, 0, 0)

        splitter = QSplitter(Qt.Horizontal)
        main_layout.addWidget(splitter)

        left_panel = QWidget()
        left_lay = QVBoxLayout(left_panel)
        left_lay.setContentsMargins(16, 16, 16, 16)

        self.grp_seq = QGroupBox()
        lay_seq = QVBoxLayout(self.grp_seq)

        self.lbl_seq1 = QLabel()
        self.txt_seq1 = QTextEdit()
        self.txt_seq1.setAcceptRichText(False)
        self.txt_seq1.setPlaceholderText(">SeqA\nHEAGAWGHEE")
        lay_seq.addWidget(self.lbl_seq1)
        lay_seq.addWidget(self.txt_seq1)

        self.lbl_seq2 = QLabel()
        self.txt_seq2 = QTextEdit()
        self.txt_seq2.setAcceptRichText(False)
        self.txt_seq2.setPlaceholderText(">SeqB\nPAWHEAE")
        lay_seq.addWidget(self.lbl_seq2)
        lay_seq.addWidget(self.txt_seq2)

        self.lbl_seq_mode = QLabel()
        self.combo_seq_mode = QComboBox()
        lay_seq.addWidget(self.lbl_seq_mode)
        lay_seq.addWidget(self.combo_seq_mode)

        row_gaps = QHBoxLayout()
        self.lbl_gap_open = QLabel()
        self.spin_gap_open = QDoubleSpinBox()
        self.spin_gap_open.setRange(0.5, 50.0)
        self.spin_gap_open.setSingleStep(0.5)
        self.spin_gap_open.setValue(10.0)
        self.lbl_gap_ext = QLabel()
        self.spin_gap_ext = QDoubleSpinBox()
        self.spin_gap_ext.setRange(0.1, 20.0)
        self.spin_gap_ext.setSingleStep(0.1)
        self.spin_gap_ext.setValue(0.5)
        row_gaps.addWidget(self.lbl_gap_open)
        row_gaps.addWidget(self.spin_gap_open)
        row_gaps.addWidget(self.lbl_gap_ext)
        row_gaps.addWidget(self.spin_gap_ext)
        lay_seq.addLayout(row_gaps)

        self.btn_align = QPushButton()
        self.btn_align.clicked.connect(self.run_alignment)
        lay_seq.addWidget(self.btn_align)

        left_lay.addWidget(self.grp_seq)
        splitter.addWidget(left_panel)

        right_panel = QWidget()
        right_lay = QVBoxLayout(right_panel)
        right_lay.setContentsMargins(16, 16, 16, 16)
        self.txt_browser = QTextBrowser()
        right_lay.addWidget(self.txt_browser)
        splitter.addWidget(right_panel)

        splitter.setSizes([450, 930])

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('sa_title'))
        self.grp_seq.setTitle(self.t('sa_title'))
        self.lbl_seq1.setText(self.t('lbl_seq1'))
        self.lbl_seq2.setText(self.t('lbl_seq2'))
        self.lbl_seq_mode.setText(self.t('lbl_seq_mode'))
        self.lbl_gap_open.setText(self.t('lbl_gap_open'))
        self.lbl_gap_ext.setText(self.t('lbl_gap_ext'))

        cur = self.combo_seq_mode.currentIndex()
        self.combo_seq_mode.blockSignals(True)
        self.combo_seq_mode.clear()
        self.combo_seq_mode.addItems(TRANSLATIONS[self.lang]['seq_modes'])
        self.combo_seq_mode.setCurrentIndex(max(0, cur))
        self.combo_seq_mode.blockSignals(False)

        self.btn_align.setText(self.t('btn_align'))

    def run_alignment(self):
        rec1, _ = parse_fasta(self.txt_seq1.toPlainText())
        rec2, _ = parse_fasta(self.txt_seq2.toPlainText())
        if not rec1 or not rec2:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_seq_empty'))
            return

        name1, seq1 = rec1[0]
        name2, seq2 = rec2[0]
        if name1 == "Sequence_1":
            name1 = "SeqA"
        if name2 == "Sequence_1":
            name2 = "SeqB"

        mode = 'global' if self.combo_seq_mode.currentIndex() == 0 else 'local'
        go = self.spin_gap_open.value()
        ge = self.spin_gap_ext.value()

        try:
            res = SequenceAligner.align_detailed(seq1, seq2, mode=mode, gap_open=go, gap_extend=ge)
        except Exception as e:
            QMessageBox.critical(self, self.t('dlg_error'), str(e))
            return

        blocks_txt = _html.escape(format_alignment_blocks(res, name1=name1[:16], name2=name2[:16], width=60))
        html_result = (
            f"<h3 style='color: #f8fafc;'>{self.t('dlg_align_res')}</h3>"
            f"<p style='color: #a7b5c9;'>"
            f"<b>{self.t('dlg_align_score')}:</b> <span style='color:#7ee787;'>{res.score:.1f}</span> &nbsp;|&nbsp; "
            f"<b>Identity:</b> {res.identity * 100:.1f}% &nbsp;|&nbsp; "
            f"<b>Similarity:</b> {res.similarity * 100:.1f}% &nbsp;|&nbsp; "
            f"<b>Gaps:</b> {res.gaps}/{res.length} &nbsp;|&nbsp; "
            f"<b>Type:</b> {res.seq_type.upper()}</p>"
            f"<pre style='font-size: 14px; font-weight: bold; background-color: #09111f; padding: 12px; color: #8de5b8;'>"
            f"{blocks_txt}</pre>"
        )
        self.txt_browser.setHtml(html_result)


