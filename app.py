"""Yoda Studio entry point and backward-compatible facade for ``yoda_ui``."""
from __future__ import annotations

import ctypes
import os
import sys

import pyvista as pv
from PySide6.QtCore import Qt
from PySide6.QtGui import QIcon, QPixmap
from PySide6.QtWidgets import QApplication, QMessageBox, QSplashScreen, QTextBrowser

if os.environ.get("QT_QPA_PLATFORM") == "offscreen":
    pv.OFF_SCREEN = True

# Core re-exports (preserved for backward compatibility and monkeypatchable test hooks)
from yoda_core.meshing import MeshParams, build_mesh, cartoon_tubes  # noqa: F401
from yoda_core.sasa import compute_sasa  # noqa: F401
from yoda_core.smiles_builder import (  # noqa: F401
    SMILES_TEMPLATES,
    SMILESParseError,
    build_ligand_from_smiles,
)
from yoda_core.structure import (  # noqa: F401
    PDBParser,
    analyze_structure,
    detect_non_covalent_interactions,
    format_pdb,
    parse_structure_text,
)

# Modular GUI re-exports from yoda_ui
from yoda_ui.dialogs import (  # noqa: F401
    LigandDiagramDialog,
    MorphDialog,
    SmilesInputDialog,
)
from yoda_ui.i18n import TRANSLATIONS, translate  # noqa: F401
from yoda_ui.theme import DARK_THEME_CSS, adjust_saturation, get_app_icon  # noqa: F401
from yoda_ui.viewer import (  # noqa: F401
    DockingController,
    ExportController,
    RulerController,
    SceneController,
    StructureReportBuilder,
    TrajectoryController,
)
from yoda_ui.widgets import (  # noqa: F401
    ResidueCellWidget,
    SequenceInspectorWidget,
    TrajectoryPlayerBar,
)
from yoda_ui.windows import (  # noqa: F401
    AlignmentWindow,
    BaseAppWindow,
    BlastWindow,
    HomeWindow,
    MSAWindow,
    StructuralAlignmentWindow,
    ViewerWindow,
)
from yoda_ui.workers import (  # noqa: F401
    BlastWorker,
    CancelToken,
    ComputeWorker,
    ComputeWorkerSignals,
    FetchWorker,
    TaskCancelledError,
    TrajectoryVTKCache,
)


def main() -> int:
    try:
        myappid = 'yodastudio.app.1.0'
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(myappid)
    except Exception:
        pass

    app = QApplication(sys.argv)
    app.setStyleSheet(DARK_THEME_CSS)
    icon_path = get_app_icon()
    if os.path.exists(icon_path):
        app.setWindowIcon(QIcon(icon_path))

    pixmap = QPixmap(icon_path) if os.path.exists(icon_path) else QPixmap(600, 600)
    if pixmap.isNull() or not os.path.exists(icon_path):
        pixmap.fill(Qt.black)
    else:
        pixmap = pixmap.scaled(600, 600, Qt.KeepAspectRatio, Qt.SmoothTransformation)

    splash = QSplashScreen(pixmap, Qt.WindowStaysOnTopHint)
    splash.showMessage("Yoda Studio is Starting...", Qt.AlignBottom | Qt.AlignCenter, Qt.white)
    splash.show()
    app.processEvents()

    home_window = HomeWindow()
    home_window.show()
    splash.finish(home_window)
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
