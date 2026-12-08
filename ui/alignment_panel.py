"""Pairwise alignment interface, using the current document as reference."""
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QLabel, QTextEdit,
                              QPushButton, QComboBox, QFileDialog, QMessageBox, QProgressBar)
from ui.analysis_job import AnalysisJob
import ui.theme as theme

class AlignmentPanel(QWidget):
    def __init__(self, core):
        super().__init__()
        self.core = core
        layout = QVBoxLayout(self)
        intro = QLabel("Compare DNA against this document (linear coordinates). Both query strands are checked. Ambiguous bases count as unresolved differences.")
        intro.setWordWrap(True)
        layout.addWidget(intro)
        row = QHBoxLayout()
        self.mode = QComboBox()
        self.mode.addItems(["global", "local"])
        row.addWidget(self.mode)
        load = QPushButton("Load query...")
        load.clicked.connect(self.load)
        row.addWidget(load)
        self.run_button = QPushButton("Align DNA")
        self.run_button.clicked.connect(self.run)
        row.addWidget(self.run_button)
        self.cancel_button = QPushButton("Cancel")
        self.cancel_button.setEnabled(False)
        self.cancel_button.clicked.connect(self.cancel)
        row.addWidget(self.cancel_button)
        coverage = QPushButton("Read coverage…")
        coverage.clicked.connect(self.open_coverage)
        row.addWidget(coverage)
        layout.addLayout(row)
        self.query = QTextEdit()
        self.query.setPlaceholderText("Paste query DNA here. Global compares full sequences; local finds the best matching region.")
        self.query.setMaximumHeight(150)
        layout.addWidget(self.query)
        self.summary = QLabel("Match +2, mismatch -1, gap open -5, gap extension -0.5")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.progress = QProgressBar(); self.progress.setRange(0, 0); self.progress.hide()
        layout.addWidget(self.progress)
        self.output = QTextEdit()
        self.output.setReadOnly(True)
        self.output.setFont(theme.mono_font(10))
        self.output.setLineWrapMode(QTextEdit.NoWrap)
        layout.addWidget(self.output, 1)
        export = QPushButton("Export alignment text...")
        export.clicked.connect(self.export)
        layout.addWidget(export)
        self.job = AnalysisJob(self)
        self.job.succeeded.connect(self.completed)
        self.job.failed.connect(self.summary.setText)
        self.job.busy_changed.connect(self.busy)
        self.query.textChanged.connect(self.invalidate)
        self.mode.currentTextChanged.connect(self.invalidate)
        core.subscribe("sequence_edited", self.invalidate)
        core.subscribe("sequence_loaded", self.invalidate)
    def invalidate(self, *_):
        self.job.cancel()
        self.output.clear()
        self.summary.setText("Input or reference changed. Run alignment to compare the current DNA.")

    def busy(self, active):
        self.progress.setVisible(active)
        self.run_button.setEnabled(not active)
        self.cancel_button.setEnabled(active)

    def cancel(self):
        self.job.cancel()
        self.summary.setText("Alignment cancelled.")

    def open_coverage(self):
        if hasattr(self.window(), "_open_coverage"):
            self.window()._open_coverage()
            return
        from ui.coverage_dialog import CoverageDialog
        dialog = CoverageDialog(self.core, self)
        dialog.exec()
    def load(self):
        path, _ = QFileDialog.getOpenFileName(self, "Load query", "", "DNA files (*.gge *.dna *.gb *.gbk *.fa *.fasta *.fna)")
        if path:
            try: self.query.setPlainText(self.core.parse_file(path).seq)
            except Exception as exc: QMessageBox.warning(self, "Cannot load query", str(exc))
    def run(self):
        self.invalidate()
        self.summary.setText("Aligning DNA in a local background process…")
        self.job.start("pairwise", reference=self.core.seq_str, query=self.query.toPlainText(), mode=self.mode.currentText())

    def completed(self, result):
        self.output.setPlainText(result["text"])
        strand = "forward" if result["strand"] == 1 else "reverse complement"
        self.summary.setText(f'{result["identity"]:.2f}% identity | {result["matches"]} exact matches | {result["mismatches"]} differences | {result["gaps"]} gap bases | {strand} | score {result["score"]:g}')
    def export(self):
        if not self.output.toPlainText(): return
        path, _ = QFileDialog.getSaveFileName(self, "Export alignment", "alignment.txt", "Text (*.txt)")
        if path:
            try:
                with open(path, "w", encoding="utf-8") as stream:
                    stream.write(self.summary.text() + "\n\n" + self.output.toPlainText())
            except OSError as exc: QMessageBox.warning(self, "Export failed", str(exc))
