"""CLI entry point for launching Yoda Studio (``yoda-studio`` command)."""
from __future__ import annotations

import ctypes
import os
import sys


def main() -> int:
    try:
        import pyvista as pv
        from PySide6.QtCore import Qt
        from PySide6.QtGui import QIcon, QPixmap
        from PySide6.QtWidgets import QApplication, QSplashScreen
    except ImportError as exc:
        sys.stderr.write(
            "Yoda Studio GUI dependencies are not installed.\n"
            "Install them with: pip install \"yoda-studio[gui]\"\n"
            f"Details: {exc}\n"
        )
        return 1

    if os.environ.get("QT_QPA_PLATFORM") == "offscreen":
        pv.OFF_SCREEN = True

    from .theme import DARK_THEME_CSS, get_app_icon
    from .windows import HomeWindow

    try:
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("yodastudio.app.3.1")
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
