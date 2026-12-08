#!/usr/bin/env python3
"""Govinde Gene Editor — an independent molecular biology workbench (PySide6)."""

import os
import sys

# Ensure project root is on sys.path so all modules resolve correctly
ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

# The generic portable self-check uses reproducible bundled fixtures. Local
# reference interoperability has its own explicit generated-reference checks.
if '--self-check' in sys.argv:os.environ['GOVINDE_LOCAL_FEATURES']='0'

# Workers must exit before loading the GUI or opening windowed-build log files.
if __name__ == "__main__" and len(sys.argv) == 4 and sys.argv[1] == "--analysis-worker":
    from smart_tools.analysis_worker import run
    run(sys.argv[2], sys.argv[3])
    sys.exit(0)

# Windowed Windows builds have no console streams. Retain diagnostics locally.
if getattr(sys, "frozen", False) and sys.stderr is None:
    try:
        from core.application_logging import create_diagnostic_stream
        log = create_diagnostic_stream()
        sys.stderr = log
        sys.stdout = log
    except OSError:
        pass

from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt

import ui.theme as theme
from ui.main_window import MainWindow, APP_NAME


def main():
    QApplication.setHighDpiScaleFactorRoundingPolicy(
        Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
    )
    app = QApplication(sys.argv)
    app.setApplicationName(APP_NAME)
    app.setApplicationDisplayName(APP_NAME)
    app.setOrganizationName("Govinde")
    # Fusion renders stylesheets consistently on Windows, macOS and Linux
    app.setStyle("Fusion")
    app.setEffectEnabled(Qt.UI_FadeMenu, True)
    app.setEffectEnabled(Qt.UI_AnimateTooltip, True)
    theme.apply()
    icon_path = os.path.join(ROOT, "assets", "icon.png")
    if os.path.isfile(icon_path):
        from PySide6.QtGui import QIcon
        app.setWindowIcon(QIcon(icon_path))

    window = MainWindow()
    if "--self-check" in sys.argv:
        from core.smoke import run_packaged_check
        from PySide6.QtCore import QTimer
        output = sys.argv[sys.argv.index("--self-check") + 1]
        # Native clipboard and window ownership must be exercised in the same
        # shown, running desktop environment as ordinary editor operations.
        app.setQuitOnLastWindowClosed(False)
        window.show()
        def check():
            status=0
            try:run_packaged_check(window, output)
            except Exception:
                import json,traceback
                error=traceback.format_exc()
                with open(output,'w',encoding='utf-8') as stream:json.dump({'passed':False,'error':error},stream,indent=2)
                if sys.stderr:print(error,file=sys.stderr)
                status=1
            finally:app.exit(status)
        QTimer.singleShot(0,check)
        return app.exec()
    window.show()
    window.enable_recovery()

    for path in sys.argv[1:]:
        if os.path.isfile(path):
            window.open_path(path)

    sys.exit(app.exec())


if __name__ == "__main__":
    sys.exit(main())
