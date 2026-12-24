"""Multiple Sequence Alignment (MSA) window."""
from __future__ import annotations

import html as _html
from PySide6.QtCore import QObject, QThreadPool
from PySide6.QtWidgets import (
    QFileDialog, QGroupBox, QHBoxLayout, QLabel, QMessageBox, QProgressBar,
    QPushButton, QTextBrowser, QTextEdit, QVBoxLayout, QWidget,
)

from yoda_core.alignment import MSAAligner, parse_fasta
from ..workers import CancelToken, ComputeWorker
from .base import BaseAppWindow


class MSAWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.last_aligned = None
        self.thread_pool = QThreadPool(self)
        self._msa_gen = 0
        self._msa_token: CancelToken | None = None
        self._inflight_signals: set[QObject] = set()
        self.setup_ui()
        self.update_language()

    def closeEvent(self, event):
        self.cancel_msa()
        self.thread_pool.clear()
        self.thread_pool.waitForDone(5000)
        super().closeEvent(event)

    def setup_ui(self):
        central = QWidget()
        self.setCentralWidget(central)
        lay = QVBoxLayout(central)
        lay.setContentsMargins(16, 16, 16, 16)

        self.grp_msa = QGroupBox()
        vlay = QVBoxLayout(self.grp_msa)
        self.txt_fasta = QTextEdit()
        self.txt_fasta.setPlaceholderText(">Seq1\nMVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSH\n>Seq2\nMVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLST\n>Seq3\nMVLSGEDKSNIKAAWGKIGGHGAEYGAEALERMFASFPTTKTYFPHFDVSH")
        self.txt_fasta.setAcceptRichText(False)
        vlay.addWidget(self.txt_fasta)

        row_btn = QHBoxLayout()
        self.btn_run = QPushButton()
        self.btn_run.clicked.connect(lambda: self.run_msa(async_run=True))
        self.btn_exp_clustal = QPushButton()
        self.btn_exp_clustal.setEnabled(False)
        self.btn_exp_clustal.clicked.connect(self.export_clustal)
        self.btn_exp_fasta = QPushButton()
        self.btn_exp_fasta.setEnabled(False)
        self.btn_exp_fasta.clicked.connect(self.export_fasta)
        row_btn.addWidget(self.btn_run, 2)
        row_btn.addWidget(self.btn_exp_clustal, 1)
        row_btn.addWidget(self.btn_exp_fasta, 1)
        vlay.addLayout(row_btn)
        lay.addWidget(self.grp_msa, 1)

        self.txt_browser = QTextBrowser()
        lay.addWidget(self.txt_browser, 2)

        # Status bar progress & cancel controls
        sb = self.statusBar()
        self.lbl_async_status = QLabel("")
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setFixedWidth(160)
        self.progress_bar.setFixedHeight(14)
        self.progress_bar.setVisible(False)
        self.btn_cancel_task = QPushButton()
        self.btn_cancel_task.setFixedHeight(22)
        self.btn_cancel_task.setStyleSheet("padding: 2px 10px; font-size: 11px;")
        self.btn_cancel_task.clicked.connect(self.cancel_msa)
        self.btn_cancel_task.setVisible(False)
        sb.addPermanentWidget(self.lbl_async_status)
        sb.addPermanentWidget(self.progress_bar)
        sb.addPermanentWidget(self.btn_cancel_task)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('msa_title'))
        self.grp_msa.setTitle(self.t('grp_msa_in'))
        self.btn_run.setText(self.t('btn_run_msa'))
        self.btn_exp_clustal.setText(self.t('btn_exp_clustal'))
        self.btn_exp_fasta.setText(self.t('btn_exp_fasta'))
        if hasattr(self, 'btn_cancel_task'):
            self.btn_cancel_task.setText(self.t('btn_cancel_task'))

    def cancel_msa(self):
        if self._msa_token is not None:
            self._msa_token.cancel()
            self._msa_token = None
        self._msa_gen += 1
        self.btn_run.setEnabled(True)
        self.progress_bar.setVisible(False)
        self.btn_cancel_task.setVisible(False)
        self.lbl_async_status.setText("")

    def _apply_msa_result(self, aligned: dict, warnings: list[str]):
        self.last_aligned = aligned
        self.btn_exp_clustal.setEnabled(True)
        self.btn_exp_fasta.setEnabled(True)

        cons = MSAAligner.conservation_line(aligned)
        n_seqs = len(aligned)
        aln_len = len(next(iter(aligned.values()))) if aligned else 0
        exact_cols = cons.count('*')
        pct_conserved = (exact_cols / max(1, aln_len)) * 100.0

        clustal_txt = _html.escape(MSAAligner.format_clustal(aligned, width=60))
        html = f"<h3 style='color: #f8fafc;'>{self.t('dlg_align_res')}</h3>"
        html += (
            f"<p style='color: #a7b5c9;'><b>Sequences:</b> {n_seqs} &nbsp;|&nbsp; "
            f"<b>Alignment Length:</b> {aln_len} &nbsp;|&nbsp; "
            f"<b>Identical Columns (*):</b> {exact_cols} ({pct_conserved:.1f}%)</p>"
        )
        if warnings:
            warn_str = _html.escape("; ".join(warnings))
            html += f"<p style='color: #f5a623; font-size: 12px;'>⚠️ {warn_str}</p>"
        html += f"<pre style='font-size: 14px; font-weight: bold; background-color: #09111f; padding: 12px; color: #8de5b8;'>{clustal_txt}</pre>"
        self.txt_browser.setHtml(html)

    def run_msa(self, async_run: bool = False):
        text = self.txt_fasta.toPlainText().strip()
        records, warnings = parse_fasta(text)
        if len(records) < 2:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_msa_format'))
            return

        if self._msa_token is not None:
            self._msa_token.cancel()
        self._msa_gen += 1
        job_gen = self._msa_gen
        token = CancelToken(job_gen)
        self._msa_token = token

        if not async_run:
            try:
                aligned = MSAAligner.align(records)
            except Exception as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))
                return
            self._apply_msa_result(aligned, warnings)
            return

        self.btn_run.setEnabled(False)
        self.lbl_async_status.setText(self.t('status_computing_msa'))
        self.progress_bar.setVisible(True)
        self.btn_cancel_task.setVisible(True)

        worker = ComputeWorker(MSAAligner.align, records, generation=job_gen, cancel_token=token)
        sig = worker.signals
        self._inflight_signals.add(sig)

        def _on_ok(g, aligned):
            if g != self._msa_gen or token.is_cancelled():
                return
            self._apply_msa_result(aligned, warnings)

        def _on_err(g, err_msg):
            if g != self._msa_gen or token.is_cancelled():
                return
            QMessageBox.critical(self, self.t('dlg_error'), err_msg)

        def _on_done(g):
            self._inflight_signals.discard(sig)
            if g != self._msa_gen:
                return
            self.btn_run.setEnabled(True)
            self.progress_bar.setVisible(False)
            self.btn_cancel_task.setVisible(False)
            self.lbl_async_status.setText("")

        sig.result_ready.connect(_on_ok)
        sig.error.connect(_on_err)
        sig.finished.connect(_on_done)
        self.thread_pool.start(worker)

    def export_clustal(self):
        if not self.last_aligned:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_exp_clustal'), "alignment.aln", "Clustal Alignment (*.aln *.txt)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(MSAAligner.format_clustal(self.last_aligned))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))

    def export_fasta(self):
        if not self.last_aligned:
            return
        path, _ = QFileDialog.getSaveFileName(self, self.t('btn_exp_fasta'), "aligned.fasta", "FASTA Files (*.fasta *.fa)")
        if path:
            try:
                with open(path, 'w', encoding='utf-8') as f:
                    f.write(MSAAligner.format_fasta(self.last_aligned))
                QMessageBox.information(self, self.t('dlg_success'), f"Saved:\n{path}")
            except OSError as e:
                QMessageBox.critical(self, self.t('dlg_error'), str(e))


