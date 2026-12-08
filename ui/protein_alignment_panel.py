"""Protein comparisons run in the existing cancellable local worker."""
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QLabel,QPlainTextEdit,
    QComboBox,QPushButton,QProgressBar,QFileDialog,QMessageBox)
from PySide6.QtCore import Signal
from core.protein import read_protein
from ui.analysis_job import AnalysisJob
import ui.theme as theme


class ProteinAlignmentPanel(QWidget):
    region_selected=Signal(int,int)
    def __init__(self,parent=None):
        super().__init__(parent)
        self.reference="";self.result=None
        layout=QVBoxLayout(self)
        intro=QLabel("Compare this protein with a query. BLOSUM62; gap opening −10, extension −0.5.\nA terminal stop is excluded. B/Z/X count as unresolved; internal stops and J/U/O are unsupported.")
        intro.setWordWrap(True);layout.addWidget(intro)
        controls=QHBoxLayout();self.mode=QComboBox();self.mode.addItems(["global","local"]);controls.addWidget(self.mode)
        load=QPushButton("Load Query…");load.clicked.connect(self.load_query);controls.addWidget(load)
        self.run_button=QPushButton("Align Proteins");self.run_button.clicked.connect(self.run);controls.addWidget(self.run_button)
        self.cancel_button=QPushButton("Cancel");self.cancel_button.clicked.connect(self.cancel);self.cancel_button.setEnabled(False);controls.addWidget(self.cancel_button)
        layout.addLayout(controls)
        self.query=QPlainTextEdit();self.query.setMaximumHeight(140);self.query.setFont(theme.mono_font(11))
        self.query.setPlaceholderText("Paste single-letter query protein here; use Load Query for FASTA/native documents.")
        layout.addWidget(self.query)
        self.summary=QLabel("Ready");self.summary.setWordWrap(True);layout.addWidget(self.summary)
        self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();layout.addWidget(self.progress)
        self.output=QPlainTextEdit();self.output.setReadOnly(True);self.output.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.output.setFont(theme.mono_font(10));layout.addWidget(self.output,1)
        layout.addWidget(QLabel("| exact · : positive substitution · . other substitution · ? unresolved · space gap"))
        buttons=QHBoxLayout()
        self.select_button=QPushButton("Select Aligned Reference Region");self.select_button.clicked.connect(self.select_region)
        self.export_button=QPushButton("Export Alignment…");self.export_button.clicked.connect(self.export)
        buttons.addWidget(self.select_button);buttons.addWidget(self.export_button);layout.addLayout(buttons)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.summary.setText)
        self.job.busy_changed.connect(self.busy)
        self.query.textChanged.connect(self.invalidate);self.mode.currentTextChanged.connect(self.invalidate)
        self.invalidate()

    def set_reference(self,reference):
        if reference!=self.reference:self.reference=reference;self.invalidate()

    def invalidate(self,*_):
        self.job.cancel();self.result=None;self.output.clear()
        self.select_button.setEnabled(False);self.export_button.setEnabled(False)
        self.summary.setText("Run alignment to compare the current sequences.")

    def busy(self,active):
        self.progress.setVisible(active);self.run_button.setEnabled(not active);self.cancel_button.setEnabled(active)

    def run(self):
        self.invalidate();self.summary.setText("Aligning proteins in a local background process…")
        self.job.start("protein_pairwise",reference=self.reference,query=self.query.toPlainText(),mode=self.mode.currentText())

    def cancel(self):
        self.job.cancel();self.summary.setText("Alignment cancelled.")

    def completed(self,result):
        self.result=result;self.output.setPlainText(result["text"])
        self.summary.setText(f"{result['identity']:.2f}% exact identity · {result['matches']} matches · {result['mismatches']} substitutions · "
            f"{result['unresolved']} unresolved · {result['gaps']} gap columns · score {result['score']:g}\n"
            f"Reference {result['reference_start']+1}–{result['reference_end']}; query {result['query_start']+1}–{result['query_end']}. "
            "Identity includes all alignment columns; local alignment omits flanks. First optimal path is shown.")
        self.select_button.setEnabled(True);self.export_button.setEnabled(True)

    def select_region(self):
        if self.result:self.region_selected.emit(self.result["reference_start"],self.result["reference_end"])

    def load_query(self):
        path,_=QFileDialog.getOpenFileName(self,"Load Query Protein","","Protein documents (*.ggp *.faa *.fasta *.fa)")
        if not path:return
        try:self.query.setPlainText(read_protein(path).sequence)
        except (OSError,ValueError) as error:QMessageBox.warning(self,"Load Query",str(error))

    def export(self):
        if not self.result:return
        path,format=QFileDialog.getSaveFileName(self,"Export Protein Alignment","protein_alignment.txt","Text (*.txt);;Aligned FASTA (*.fasta)")
        if not path:return
        from core.protein import _atomic_text
        result=self.result
        text=(">reference\n"+result["aligned_reference"]+"\n>query\n"+result["aligned_query"]+"\n"
              if "FASTA" in format else self.summary.text()+"\n\n"+self.output.toPlainText())
        try:_atomic_text(path,text)
        except OSError as error:QMessageBox.warning(self,"Export Alignment",str(error))
