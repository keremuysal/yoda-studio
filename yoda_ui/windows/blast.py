"""NCBI BLAST search window."""
from __future__ import annotations

import html as _html
from PySide6.QtWidgets import (
    QComboBox, QGroupBox, QHBoxLayout, QLabel, QMessageBox, QPushButton,
    QTextBrowser, QTextEdit, QVBoxLayout, QWidget,
)

from ..workers import BlastWorker
from .base import BaseAppWindow


class BlastWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.worker = None
        self.setup_ui()
        self.update_language()

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)
        lay.setContentsMargins(16, 16, 16, 16)

        self.grp_in = QGroupBox()
        vlay = QVBoxLayout(self.grp_in)

        self.txt_query = QTextEdit()
        self.txt_query.setAcceptRichText(False)
        self.txt_query.setMaximumHeight(150)
        vlay.addWidget(self.txt_query)

        hlay = QHBoxLayout()
        self.lbl_prog = QLabel()
        self.combo_prog = QComboBox()
        self.combo_prog.addItems(["blastp (Protein)", "blastn (Nucleotide)"])
        hlay.addWidget(self.lbl_prog)
        hlay.addWidget(self.combo_prog)

        self.lbl_db = QLabel()
        self.combo_db = QComboBox()
        self.combo_db.addItems(["swissprot", "pdb", "nr"])
        hlay.addWidget(self.lbl_db)
        hlay.addWidget(self.combo_db)
        hlay.addStretch()
        vlay.addLayout(hlay)

        row_btns = QHBoxLayout()
        self.btn_run = QPushButton()
        self.btn_run.clicked.connect(self.run_blast)
        self.btn_cancel = QPushButton()
        self.btn_cancel.setEnabled(False)
        self.btn_cancel.clicked.connect(self.cancel_blast)
        row_btns.addWidget(self.btn_run, 3)
        row_btns.addWidget(self.btn_cancel, 1)
        vlay.addLayout(row_btns)

        self.lbl_status = QLabel()
        self.lbl_status.setStyleSheet("color: #a7b5c9; font-weight: bold;")
        vlay.addWidget(self.lbl_status)
        lay.addWidget(self.grp_in)

        self.txt_browser = QTextBrowser()
        lay.addWidget(self.txt_browser, 1)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('blast_title'))
        self.grp_in.setTitle(self.t('grp_blast_in'))
        self.lbl_prog.setText(self.t('lbl_blast_prog'))
        self.lbl_db.setText(self.t('lbl_blast_db'))
        self.btn_run.setText(self.t('btn_run_blast'))
        self.btn_cancel.setText(self.t('btn_cancel_blast'))
        self.lbl_status.setText(self.t('blast_status_idle'))

    def run_blast(self):
        seq = self.txt_query.toPlainText().strip()
        if not seq:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_blast_empty'))
            return

        prog = self.combo_prog.currentText().split()[0]
        db = self.combo_db.currentText()

        self.btn_run.setEnabled(False)
        self.btn_cancel.setEnabled(True)
        self.txt_browser.clear()

        self.worker = BlastWorker(seq, prog, db)
        self.worker.progress.connect(self.lbl_status.setText)
        self.worker.error.connect(self.on_blast_error)
        self.worker.result_ready.connect(self.on_blast_finished)
        self.worker.start()

    def cancel_blast(self):
        if self.worker and self.worker.isRunning():
            self.worker.cancel()
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.lbl_status.setText(self.t('blast_status_cancelled'))

    def on_blast_error(self, err_str):
        self.lbl_status.setText(f"Error: {err_str}")
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        QMessageBox.critical(self, self.t('dlg_error'), err_str)

    def on_blast_finished(self, res_text):
        self.lbl_status.setText(self.t('blast_status_idle'))
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.txt_browser.setHtml(f"<pre style='font-size: 13px; color: #8de5b8;'>{_html.escape(res_text)}</pre>")

    def closeEvent(self, event):
        if self.worker and self.worker.isRunning():
            self.worker.cancel()
            self.worker.wait(1500)
        super().closeEvent(event)


