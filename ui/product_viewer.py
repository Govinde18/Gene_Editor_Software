"""Product viewer: shows an assembled / ligated product with a map and a report."""

from __future__ import annotations
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QTextEdit,
    QApplication, QSplitter, QFileDialog, QMessageBox,
)
from PySide6.QtCore import Qt, Signal

import ui.theme as theme
from core.sequence import Sequence
from ui.map_widget import MapCanvas


class ProductViewerDialog(QDialog):
    open_requested = Signal(object)     # Sequence

    def __init__(self, sequence: Sequence, report_text: str = "", parent=None):
        super().__init__(parent)
        self.sequence = sequence
        self.setWindowTitle(f"Product — {sequence.name}")
        self.resize(960, 640)

        layout = QVBoxLayout(self)
        title = QLabel(f"{sequence.name}  —  {len(sequence):,} bp  ({sequence.topology})")
        title.setProperty("role", "title")
        layout.addWidget(title)

        split = QSplitter(Qt.Horizontal)
        self._map = MapCanvas()
        self._map.set_sequence(sequence)
        split.addWidget(self._map)

        right = QVBoxLayout()
        rw = QLabel()
        self._report = QTextEdit()
        self._report.setReadOnly(True)
        self._report.setFont(theme.mono_font(9))
        self._report.setText(report_text)
        rwid = QTextEdit()
        container = QSplitter(Qt.Vertical)
        container.addWidget(self._report)
        split.addWidget(container)
        split.setSizes([520, 440])
        layout.addWidget(split, 1)

        btns = QHBoxLayout()
        b_open = QPushButton("Open in new tab")
        b_open.setProperty("primary", "true")
        b_open.clicked.connect(self._open)
        b_save = QPushButton("Save as…")
        b_save.clicked.connect(self._save)
        b_copy = QPushButton("Copy sequence")
        b_copy.clicked.connect(lambda: QApplication.clipboard().setText(sequence.seq))
        b_close = QPushButton("Close")
        b_close.clicked.connect(self.accept)
        btns.addWidget(b_open); btns.addWidget(b_save); btns.addWidget(b_copy)
        btns.addStretch(); btns.addWidget(b_close)
        layout.addLayout(btns)

    def _open(self):
        self.open_requested.emit(self.sequence)
        self.accept()

    def _save(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Save product", f"{self.sequence.name}.dna",
            "DNA document (*.dna);;GenBank (*.gb);;FASTA (*.fasta)")
        if not path:
            return
        from core.engine import CoreEngine
        eng = CoreEngine()
        eng.sequence = self.sequence
        try:
            eng.save(path)
        except Exception as e:
            QMessageBox.critical(self, "Save", str(e))
