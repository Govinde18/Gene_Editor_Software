"""Read coverage and difference review on the current linearized reference."""
import csv
from pathlib import Path
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QLabel, QTextEdit,
    QPushButton, QFileDialog, QMessageBox, QProgressBar, QTabWidget, QTableWidget,
    QTableWidgetItem, QHeaderView, QWidget, QSpinBox,QCheckBox)
from core.sequence import normalize_dna
from ui.analysis_job import AnalysisJob
import ui.theme as theme


class CoveragePlot(QWidget):
    position_clicked = Signal(int)

    def __init__(self):
        super().__init__()
        self.depth = []
        self.setMinimumHeight(105)
        self.setToolTip("Click the coverage plot to open that position in Sequence view.")

    def paintEvent(self, event):
        p = QPainter(self)
        p.fillRect(self.rect(), QColor(theme.c("surface")))
        if not self.depth: return
        width, height = max(1, self.width()-24), max(1, self.height()-30)
        maximum = max(1, max(self.depth))
        # Each pixel displays the minimum–maximum range; narrow gaps stay visible.
        for x in range(width):
            a = x*len(self.depth)//width
            b = max(a+1, (x+1)*len(self.depth)//width)
            values = self.depth[a:b]
            lo, hi = min(values), max(values)
            p.setPen(QColor(theme.c("accent")))
            p.drawLine(x+12, height+5, x+12, int(height+5-height*hi/maximum))
            if lo == 0:
                p.setPen(QColor(theme.c("warning")))
                p.drawPoint(x+12, height+6)
        p.setPen(QColor(theme.c("text")))
        p.drawText(12, self.height()-5, f"1     Coverage depth (maximum {maximum}×)")
        p.drawText(self.width()-95, self.height()-5, str(len(self.depth)))

    def mousePressEvent(self, event):
        if self.depth and event.button() == Qt.LeftButton:
            fraction = (event.position().x()-12)/max(1, self.width()-24)
            self.position_clicked.emit(max(0, min(len(self.depth)-1, int(fraction*len(self.depth)))))


def parse_reads(text):
    names, sequences = [], []
    for line in text.splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            names.append(line[1:].strip() or f"Read {len(names)+1}")
            sequences.append("")
        elif sequences: sequences[-1] += line
        else: raise ValueError("Each read needs a FASTA >name header")
    if not 1 <= len(names) <= 30: raise ValueError("Enter 1–30 named reads")
    sequences = [normalize_dna(s) for s in sequences]
    if not all(sequences): raise ValueError("Every read must contain DNA")
    return names, sequences


class CoverageDialog(QDialog):
    position_requested = Signal(int)
    alignment_ready = Signal(object)

    def __init__(self, core, parent=None):
        super().__init__(parent)
        self.core, self.result = core, None
        self._loaded_qualities={}
        self.setWindowTitle("Read coverage and differences")
        self.resize(1050, 760)
        layout = QVBoxLayout(self)
        intro = QLabel('Review reads in both orientations, including circular-origin spans. Nonunique placements are excluded. Quality filtering uses supplied Phred values; no statistical variant calling is performed. Whole-plasmid mode uses seeded circular minimum-edit verification for long consensus reads.')
        intro.setWordWrap(True); layout.addWidget(intro)
        row = QHBoxLayout()
        load = QPushButton("Load reads…"); load.clicked.connect(self.load)
        self.run_button = QPushButton("Review coverage"); self.run_button.clicked.connect(self.run)
        self.cancel_button = QPushButton("Cancel"); self.cancel_button.clicked.connect(self.cancel)
        self.cancel_button.setEnabled(False)
        self.export_button = QPushButton("Export report…"); self.export_button.clicked.connect(self.export)
        self.export_button.setEnabled(False)
        self.sequence_button = QPushButton("Show in Sequence")
        self.sequence_button.setEnabled(False)
        self.sequence_button.clicked.connect(self.show_in_sequence)
        for button in (load, self.run_button, self.cancel_button, self.export_button): row.addWidget(button)
        row.addWidget(QLabel("Minimum identity:"))
        self.min_identity = QSpinBox(); self.min_identity.setRange(0,100)
        self.min_identity.setValue(80); self.min_identity.setSuffix("%")
        row.addWidget(self.min_identity)
        self.min_quality=QSpinBox();self.min_quality.setRange(0,60);row.addWidget(QLabel('Minimum Q'));row.addWidget(self.min_quality)
        self.whole=QCheckBox('Whole-plasmid consensus');row.addWidget(self.whole)
        layout.addLayout(row)
        layout.addWidget(self.sequence_button)
        self.input = QTextEdit(); self.input.setMaximumHeight(130)
        self.min_quality.valueChanged.connect(self.invalidate);self.whole.toggled.connect(self.invalidate)
        self.input.setPlaceholderText(">forward_read\nACGT…\n>reverse_read\nACGT…")
        layout.addWidget(self.input)
        self.status = QLabel("Load FASTA or AB1 reads, or paste multi-record FASTA. Source files are never changed.")
        self.status.setWordWrap(True); layout.addWidget(self.status)
        self.progress = QProgressBar(); self.progress.setRange(0, 0); self.progress.hide()
        layout.addWidget(self.progress)
        self.plot = CoveragePlot(); layout.addWidget(self.plot)
        self.plot.position_clicked.connect(self.position_requested)
        tabs = QTabWidget(); layout.addWidget(tabs, 1)
        self.read_table = self._table(tabs, "Reads", ["Read", "Strand", "Start", "End", "Identity", "Differences", "Placement"])
        self.difference_table = self._table(tabs, "Differences", ["Read", "Position", "Type", "Reference", "Observed"])
        self.gap_table = self._table(tabs, "Uncovered regions", ["Start", "End", "Length"])
        self.read_table.cellDoubleClicked.connect(lambda row, col: self._jump(self.read_table, row, 2))
        self.difference_table.cellDoubleClicked.connect(lambda row, col: self._jump(self.difference_table, row, 1))
        self.gap_table.cellDoubleClicked.connect(lambda row, col: self._jump(self.gap_table, row, 0))
        note = QLabel("Double-click a row or click the plot to inspect Sequence view. Tables show up to 1,000 rows; CSV exports contain the full report. Differences are observations, not confirmed variants.")
        note.setWordWrap(True); layout.addWidget(note)
        close = QPushButton("Close"); close.clicked.connect(self.accept); layout.addWidget(close)
        self.job = AnalysisJob(self)
        self.job.succeeded.connect(self.completed)
        self.job.failed.connect(self.status.setText)
        self.job.busy_changed.connect(self.busy)
        self.input.textChanged.connect(self.invalidate)
        self.min_identity.valueChanged.connect(self.invalidate)
        core.subscribe("sequence_edited", self.invalidate)
        core.subscribe("sequence_loaded", self.invalidate)
        self.finished.connect(self._closed)

    def _closed(self, *_):
        self.job.cancel()
        self.core.unsubscribe("sequence_edited", self.invalidate)
        self.core.unsubscribe("sequence_loaded", self.invalidate)

    @staticmethod
    def _table(tabs, title, headers):
        table = QTableWidget(0, len(headers))
        table.setHorizontalHeaderLabels(headers)
        table.setEditTriggers(QTableWidget.NoEditTriggers)
        table.setSelectionBehavior(QTableWidget.SelectRows)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        tabs.addTab(table, title)
        return table

    def _jump(self, table, row, column):
        item = table.item(row, column)
        if item:
            try: self.position_requested.emit(max(0, int(item.text())-1))
            except ValueError: pass

    def busy(self, active):
        self.progress.setVisible(active)
        self.cancel_button.setEnabled(active)
        self.run_button.setEnabled(not active)

    def invalidate(self, *_):
        self.job.cancel()
        self.result = None
        self.plot.depth = []; self.plot.update()
        for table in (self.read_table, self.difference_table, self.gap_table): table.setRowCount(0)
        self.export_button.setEnabled(False)
        self.sequence_button.setEnabled(False)
        self.status.setText("Input or reference changed. Run coverage review again.")

    def cancel(self):
        self.job.cancel()
        self.status.setText("Analysis cancelled.")

    def show_in_sequence(self):
        if self.result is not None:self.alignment_ready.emit(self.result)

    def load(self):
        paths, _ = QFileDialog.getOpenFileNames(self, "Load reads", "", "Reads (*.fa *.fasta *.fna *.fastq *.fq *.ab1 *.abi *.scf *.ggetrace)")
        if not paths: return
        try:
            from Bio import SeqIO
            records = []
            qualities={}
            if sum(Path(p).stat().st_size for p in paths) > 8_000_000:
                raise ValueError("Choose read files totaling less than 8 MB")
            for path in paths:
                if Path(path).suffix.lower() in (".ab1", ".abi",'.scf','.ggetrace'):
                    from core.chromatogram import load_chromatogram
                    trace=load_chromatogram(path);records.append((Path(path).stem,trace.sequence));qualities[(Path(path).stem,trace.sequence)]=trace.qualities or None
                elif Path(path).suffix.lower() in ('.fastq','.fq'):
                    for record in SeqIO.parse(path,'fastq'):
                        seq=normalize_dna(str(record.seq));records.append((record.id,seq));qualities[(record.id,seq)]=record.letter_annotations.get('phred_quality')
                else:
                    with open(path, encoding="utf-8-sig") as stream:
                        names, sequences = parse_reads(stream.read())
                    records.extend(zip(names, sequences))
            if not 1 <= len(records) <= 30: raise ValueError("Choose 1–30 reads")
            self.input.setPlainText("".join(f">{name}\n{seq}\n" for name, seq in records))
            self._loaded_qualities=qualities
            self.status.setText(f'Loaded {len(records)} reads and available Phred values. Sequence edits discard the quality association for the edited read.')
        except (OSError, ValueError) as exc: QMessageBox.warning(self, "Cannot load reads", str(exc))

    def run(self):
        self.invalidate()
        try:
            names, sequences = parse_reads(self.input.toPlainText())
            self.status.setText("Aligning reads in a local background process…")
            qualities=[self._loaded_qualities.get((n,s)) for n,s in zip(names,sequences)]
            if self.whole.isChecked():
                if self.core.sequence is None or not self.core.sequence.is_circular:raise ValueError('Whole-plasmid mode requires a circular reference')
                self.job.start('reference_review',reference=self.core.seq_str,names=names,sequences=sequences,min_identity=self.min_identity.value(),read_qualities=qualities,min_quality=self.min_quality.value())
            else:self.job.start("coverage", reference=self.core.seq_str, names=names, sequences=sequences, min_identity=self.min_identity.value(),circular=bool(self.core.sequence and self.core.sequence.is_circular),read_qualities=qualities,min_quality=self.min_quality.value())
        except ValueError as exc: self.status.setText(str(exc))

    @staticmethod
    def _fill(table, rows):
        table.setUpdatesEnabled(False)
        table.setRowCount(min(len(rows), 1000))
        for i, row in enumerate(rows[:1000]):
            for j, value in enumerate(row): table.setItem(i, j, QTableWidgetItem(str(value)))
        table.setUpdatesEnabled(True)

    def completed(self, result):
        self.result = result
        self.plot.depth = result["depth"]; self.plot.update()
        self.status.setText(f'{result["covered"]:,}/{result["length"]:,} bases covered ({100*result["covered"]/result["length"]:.1f}%) | mean depth {result["mean_depth"]:.2f}× | {len(result["differences"])} difference observations | {sum(r["status"] == "placed" for r in result["reads"])} uniquely placed reads')
        self._fill(self.read_table, [[r["name"], "+" if r["strand"] == 1 else "−", r["start"], r["end"], f'{r["identity"]:.2f}%', r["differences"], r["status"]] for r in result["reads"]])
        self._fill(self.difference_table, [[r[k] for k in ("read", "position", "kind", "reference", "observed")] for r in result["differences"]])
        self._fill(self.gap_table, [[a, b, b-a+1] for a, b in result["uncovered"]])
        self.export_button.setEnabled(True)
        self.sequence_button.setEnabled(True)

    def export(self):
        if not self.result: return
        path, _ = QFileDialog.getSaveFileName(self, "Export coverage report", "coverage.csv", "CSV (*.csv)")
        if not path: return
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as stream:
                writer = csv.writer(stream)
                writer.writerow(["Linear reference; no quality filtering; nonunique placements excluded"])
                writer.writerow(["Minimum read identity %", self.result["min_identity"]])
                writer.writerow(["Position", "Depth"])
                writer.writerows(enumerate(self.result["depth"], 1))
                writer.writerow([])
                writer.writerow(["Read", "Position", "Type", "Reference", "Observed"])
                for event in self.result["differences"]:
                    writer.writerow([event[k] for k in ("read", "position", "kind", "reference", "observed")])
                writer.writerow([])
                writer.writerow(["Read", "Strand", "Start", "End", "Identity %", "Score", "Status"])
                for read in self.result["reads"]:
                    writer.writerow([read[k] for k in ("name", "strand", "start", "end", "identity", "score", "status")])
        except OSError as exc: QMessageBox.warning(self, "Cannot export", str(exc))
