"""Cancellable subprocess jobs: alignment never occupies the GUI thread."""
import json
import sys
import tempfile
from pathlib import Path
from PySide6.QtCore import QObject, QProcess, QTimer, Signal


class AnalysisJob(QObject):
    succeeded = Signal(object)
    failed = Signal(str)
    busy_changed = Signal(bool)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.process = None
        self._folder = None
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self._timeout)
        from PySide6.QtWidgets import QApplication
        app = QApplication.instance()
        if app is not None: app.aboutToQuit.connect(self.cancel)
        if parent is not None: parent.destroyed.connect(self.cancel)

    def start(self, kind, **args):
        self.cancel()
        self._folder = tempfile.TemporaryDirectory(prefix="govinde-analysis-")
        folder = Path(self._folder.name)
        (folder / "input.json").write_text(json.dumps({"kind": kind, "args": args}), encoding="utf-8")
        self.process = QProcess(self)
        process = self.process
        command = [] if getattr(sys, "frozen", False) else [str(Path(__file__).resolve().parents[1] / "main.py")]
        command += ["--analysis-worker", str(folder / "input.json"), str(folder / "output.json")]
        process.finished.connect(lambda code, status: self._finish(process, code))
        process.errorOccurred.connect(lambda error: self._error(process, error))
        self.busy_changed.emit(True)
        process.start(sys.executable, command)
        self._limit=180_000 if kind in ('advanced_msa','contigs','reference_review','ncbi_import','bulk_annotation') else 60_000
        self._timer.start(self._limit)

    def _finish(self, process, code):
        if process is not self.process: return
        try:
            path = Path(self._folder.name) / "output.json"
            if code != 0 or not path.exists():
                raise ValueError("Analysis stopped unexpectedly. Try shorter sequences.")
            result = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            result = {"error": str(exc)}
        self._cleanup()
        if "error" in result: self.failed.emit(result["error"])
        else: self.succeeded.emit(result["result"])

    def _error(self, process, error):
        if process is self.process and error == QProcess.FailedToStart:
            self._cleanup()
            self.failed.emit("Cannot start the local analysis process.")

    def _cleanup(self):
        self._timer.stop()
        process, self.process = self.process, None
        if process is not None: process.deleteLater()
        if self._folder:
            self._folder.cleanup(); self._folder = None
        self.busy_changed.emit(False)

    def cancel(self):
        if self.process is not None:
            process, self.process = self.process, None
            process.kill()
            process.waitForFinished(1500)
            self.process = process
            self._cleanup()

    def _timeout(self):
        self.cancel()
        self.failed.emit(f"Analysis exceeded {getattr(self,'_limit',60000)//1000} seconds. Use fewer or shorter sequences.")
