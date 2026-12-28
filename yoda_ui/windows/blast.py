"""NCBI BLAST search window with TSV export and 3D Viewer launch."""
from __future__ import annotations

import html as _html
import re
from PySide6.QtWidgets import (
    QComboBox, QFileDialog, QGroupBox, QHBoxLayout, QLabel, QMessageBox,
    QPushButton, QTextBrowser, QTextEdit, QVBoxLayout, QWidget,
)

from ..workers import BlastWorker
from .base import BaseAppWindow

_PDB_HIT_PATTERNS = (
    re.compile(r"\bpdb\|([0-9][A-Za-z0-9]{3})(?:\|[A-Za-z0-9]+)?", re.IGNORECASE),
    re.compile(r"\b([0-9][A-Za-z0-9]{3})_[A-Za-z0-9]+\b"),
    re.compile(r"\b([0-9][A-Za-z0-9]{3})\b"),
)


def extract_pdb_id(text: str) -> str | None:
    """Extract a 4-character PDB ID from a BLAST hit line or selected text."""
    if not text:
        return None
    for pat in _PDB_HIT_PATTERNS:
        m = pat.search(text)
        if m:
            return m.group(1).upper()
    return None


def format_blast_tsv(raw_text: str) -> str:
    """Convert raw BLAST text lines into a clean TSV table."""
    lines = ["Line\tPDB_ID\tContent"]
    for idx, line in enumerate((raw_text or "").splitlines(), 1):
        stripped = line.strip()
        if not stripped:
            continue
        pdb_id = extract_pdb_id(stripped) or ""
        safe = stripped.replace("\t", " ")
        lines.append(f"{idx}\t{pdb_id}\t{safe}")
    return "\n".join(lines) + "\n"


class BlastWindow(BaseAppWindow):
    def __init__(self, home_window, lang):
        super().__init__(home_window, lang)
        self.worker = None
        self.last_result_text = ""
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

        row_actions = QHBoxLayout()
        self.btn_export_tsv = QPushButton()
        self.btn_export_tsv.setEnabled(False)
        self.btn_export_tsv.clicked.connect(lambda: self.export_tsv())
        self.btn_open_3d = QPushButton()
        self.btn_open_3d.setEnabled(False)
        self.btn_open_3d.clicked.connect(self.open_selected_in_viewer)
        row_actions.addWidget(self.btn_export_tsv)
        row_actions.addWidget(self.btn_open_3d)
        row_actions.addStretch()
        lay.addLayout(row_actions)

    def update_language(self):
        self.update_base_language()
        self.setWindowTitle(self.t('blast_title'))
        self.grp_in.setTitle(self.t('grp_blast_in'))
        self.lbl_prog.setText(self.t('lbl_blast_prog'))
        self.lbl_db.setText(self.t('lbl_blast_db'))
        self.btn_run.setText(self.t('btn_run_blast'))
        self.btn_cancel.setText(self.t('btn_cancel_blast'))
        self.btn_export_tsv.setText(self.t('btn_blast_export_tsv'))
        self.btn_open_3d.setText(self.t('btn_blast_open_3d'))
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
        self.btn_export_tsv.setEnabled(False)
        self.btn_open_3d.setEnabled(False)
        self.last_result_text = ""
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
        self.last_result_text = res_text or ""
        self.lbl_status.setText(self.t('blast_status_idle'))
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        has_res = bool(self.last_result_text.strip())
        self.btn_export_tsv.setEnabled(has_res)
        self.btn_open_3d.setEnabled(has_res)
        self.txt_browser.setHtml(f"<pre style='font-size: 13px; color: #8de5b8;'>{_html.escape(self.last_result_text)}</pre>")

    def export_tsv(self, path: str | None = None) -> bool:
        if not self.last_result_text.strip():
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_blast_no_results'))
            return False
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, self.t('btn_blast_export_tsv'), "blast_hits.tsv", "TSV (*.tsv)")
        if not path:
            return False
        try:
            with open(path, "w", encoding="utf-8") as f:
                f.write(format_blast_tsv(self.last_result_text))
            return True
        except OSError as exc:
            QMessageBox.critical(self, self.t('dlg_error'), str(exc))
            return False

    def open_selected_in_viewer(self, viewer=None) -> str | None:
        selected = self.txt_browser.textCursor().selectedText()
        pdb_id = extract_pdb_id(selected) or extract_pdb_id(self.last_result_text)
        if not pdb_id:
            QMessageBox.warning(self, self.t('dlg_error'), self.t('err_blast_no_pdb'))
            return None
        target_viewer = viewer
        if target_viewer is None and self.home_window is not None:
            if hasattr(self.home_window, "open_viewer"):
                self.home_window.open_viewer()
            target_viewer = (
                getattr(self.home_window, "viewer", None)
                or getattr(self.home_window, "viewer_win", None)
            )
        if target_viewer is None:
            from .viewer import ViewerWindow
            target_viewer = ViewerWindow(self.home_window, self.lang)
            target_viewer.show()
            self._launched_viewer = target_viewer
        target_viewer.fetch_pdb(pdb_id)
        return pdb_id

    def closeEvent(self, event):
        if self.worker and self.worker.isRunning():
            self.worker.cancel()
            self.worker.wait(1500)
        super().closeEvent(event)
