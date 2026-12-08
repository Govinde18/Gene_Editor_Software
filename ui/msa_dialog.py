"""Multiple-sequence alignment tool, kept out of the existing document layout."""
import html
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QPushButton,
    QLabel, QTextEdit, QFileDialog, QMessageBox, QApplication, QProgressBar, QSpinBox,QComboBox,QFormLayout,QLineEdit,QDialogButtonBox)
from Bio.Align import MultipleSeqAlignment
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
from Bio import AlignIO
from smart_tools.msa import parse_sequences, MultipleAlignment
from ui.analysis_job import AnalysisJob
from PySide6.QtCore import Signal
import ui.theme as theme

class MSADialog(QDialog):
    alignment_requested=Signal(object)
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Multiple sequence alignment")
        self.resize(1060, 740)
        self.result = None
        self.input_dirty = False
        layout = QVBoxLayout(self)
        label = QLabel('Align DNA, RNA or protein locally. Choose a real alignment engine or the bounded DNA reference-star method. Inputs must have the same orientation; all output rows are verified against the inputs.')
        label.setWordWrap(True); layout.addWidget(label)
        options=QHBoxLayout();self.molecule=QComboBox();self.molecule.addItems(['DNA','RNA','protein']);options.addWidget(self.molecule)
        self.engine=QComboBox();self.engine.addItems(['MUSCLE','MAFFT','Clustal Omega','T-Coffee','Built-in DNA star']);options.addWidget(self.engine)
        self.strategy=QComboBox();self.strategy.addItems(['default','accurate','fast']);options.addWidget(self.strategy)
        self.threads=QSpinBox();self.threads.setRange(1,8);self.threads.setValue(2);options.addWidget(QLabel('Threads'));options.addWidget(self.threads)
        settings=QPushButton('Engine Settings…');settings.clicked.connect(self.engine_settings);options.addWidget(settings);layout.addLayout(options)
        self.engine_overrides={};self._advanced_result=None
        from PySide6.QtCore import QSettings
        self.engine_overrides=QSettings('Govinde','Govinde Gene Editor').value('alignment_engine_paths',{}) or {}
        if not isinstance(self.engine_overrides,dict):self.engine_overrides={}
        row = QHBoxLayout()
        load = QPushButton("Load FASTA..."); load.clicked.connect(self.load)
        self.run_button = QPushButton("Align sequences"); self.run_button.clicked.connect(self.run)
        self.cancel_button = QPushButton("Cancel"); self.cancel_button.clicked.connect(self.cancel)
        self.cancel_button.setEnabled(False)
        save = QPushButton("Export alignment..."); save.clicked.connect(self.save)
        for button in [load,self.run_button,self.cancel_button,save]: row.addWidget(button)
        self.open_document_button=QPushButton('Open Alignment Document');self.open_document_button.setEnabled(False);self.open_document_button.clicked.connect(self.open_document);row.addWidget(self.open_document_button)
        layout.addLayout(row)
        self.input = QTextEdit(); self.input.setMaximumHeight(170)
        self.input.setPlaceholderText(">reference\nACGTACGT\n>sample\nACGTTCGT\n>sample2\nACGTTACGT")
        self.input.textChanged.connect(self.invalidate)
        layout.addWidget(self.input)
        self.status = QLabel('Paste 2–200 DNA/RNA/protein FASTA sequences. The built-in DNA star method supports up to 30 sequences.')
        self.status.setWordWrap(True); layout.addWidget(self.status)
        self.progress = QProgressBar(); self.progress.setRange(0,0); self.progress.hide()
        layout.addWidget(self.progress)
        pages = QHBoxLayout(); pages.addWidget(QLabel("Display page (400 columns each):"))
        self.page = QSpinBox(); self.page.setRange(1,1)
        self.page.valueChanged.connect(self.render_result)
        pages.addWidget(self.page); pages.addStretch(); layout.addLayout(pages)
        self.output = QTextEdit(); self.output.setReadOnly(True)
        self.output.setLineWrapMode(QTextEdit.NoWrap); self.output.setFont(theme.mono_font(11))
        layout.addWidget(self.output,1)
        close = QPushButton("Close"); close.clicked.connect(self.accept); layout.addWidget(close)
        self.job = AnalysisJob(self)
        self.job.succeeded.connect(self.completed)
        self.job.failed.connect(self.status.setText)
        self.job.busy_changed.connect(self.busy)
        self.finished.connect(lambda *_: self.job.cancel())
        for combo in (self.molecule,self.engine,self.strategy):combo.currentIndexChanged.connect(self.invalidate)
        self.threads.valueChanged.connect(self.invalidate)
    def invalidate(self):
        if hasattr(self,"job"): self.job.cancel()
        self.result = None
        self._advanced_result=None
        self.open_document_button.setEnabled(False)
        self.output.clear()
        self.status.setText("Input changed. Run alignment to compare the current sequences.")

    def load(self):
        path,_ = QFileDialog.getOpenFileName(self,"Open sequences","","FASTA (*.fa *.fasta *.fna)")
        if path:
            try:
                with open(path,encoding="utf-8-sig") as stream: self.input.setPlainText(stream.read())
            except OSError as exc: QMessageBox.warning(self,"Cannot open file",str(exc))
    def run(self):
        self.invalidate()
        try:
            if self.engine.currentText()!='Built-in DNA star':
                from smart_tools.advanced_msa import parse_input
                names,sequences=parse_input(self.input.toPlainText(),self.molecule.currentText())
                self.status.setText('Aligning locally with '+self.engine.currentText()+'…')
                self.job.start('advanced_msa',names=names,sequences=sequences,molecule=self.molecule.currentText(),engine=self.engine.currentText(),paths=self.engine_overrides,threads=self.threads.value(),strategy=self.strategy.currentText());return
            if self.molecule.currentText()!='DNA':raise ValueError('Choose MUSCLE, MAFFT or another configured engine for RNA/protein alignment')
            names, sequences = parse_sequences(self.input.toPlainText())
            self.status.setText("Aligning sequences in a local background process…")
            self.job.start("msa", names=names, sequences=sequences)
        except ValueError as exc:
            self.result=None; self.output.clear(); self.status.setText(str(exc))
    def completed(self, result):
        if result.get('format')=='gge-alignment':
            from core.alignment_io import validate_alignment
            from collections import Counter
            self._advanced_result=validate_alignment(result);rows=result['rows'];protein=result['molecule']=='protein';consensus=[];conserved=[]
            for col in zip(*rows):
                counts=Counter(c for c in col if c not in '-.?');best=counts.most_common(2)
                consensus.append(best[0][0] if best and (len(best)==1 or best[0][1]>best[1][1]) else 'X' if protein else 'N')
                conserved.append('*' if len(set(col))==1 and col[0] not in '-.?' else ' ')
            self.result=MultipleAlignment(result['names'],rows,''.join(consensus),''.join(conserved),result['notes'])
        else:self.result = MultipleAlignment(**result)
        self.open_document_button.setEnabled(True)
        self.page.blockSignals(True)
        self.page.setRange(1,max(1,(len(self.result.rows[0])+399)//400)); self.page.setValue(1)
        self.page.blockSignals(False)
        self.render_result()
        self.status.setText(f"{len(self.result.names)} sequences | {len(self.result.rows[0])} columns | {self.result.conserved.count('*')} fully conserved columns. {self.result.method}. Export includes every page.")

    def busy(self, active):
        self.progress.setVisible(active)
        self.run_button.setEnabled(not active)
        self.cancel_button.setEnabled(active)

    def open_document(self):
        if not self.result:return
        data=self._advanced_result or dict(format='gge-alignment',version=1,name='Multiple sequence alignment',molecule='DNA',names=list(self.result.names),rows=list(self.result.rows),notes=self.result.method)
        from core.alignment_io import validate_alignment
        try:validate_alignment(data)
        except ValueError as exc:self.status.setText(str(exc));return
        self.alignment_requested.emit(data);self.accept()

    def cancel(self):
        self.job.cancel()
        self.status.setText("Alignment cancelled.")

    def engine_settings(self):
        from smart_tools.advanced_msa import engine_paths,ENGINES
        from pathlib import Path
        dialog=QDialog(self);dialog.setWindowTitle('Local Alignment Engines');layout=QVBoxLayout(dialog)
        note=QLabel('MUSCLE and MAFFT are bundled. Select installed executables for other engines. No sequences are uploaded. T-Coffee requires a compatible local installation; a native Windows binary is not supplied.')
        note.setWordWrap(True);layout.addWidget(note);form=QFormLayout();layout.addLayout(form);fields={}
        for name,path in engine_paths(self.engine_overrides).items():
            row=QHBoxLayout();field=QLineEdit(path);fields[name]=field;row.addWidget(field,1);browse=QPushButton('Browse…')
            def pick(checked=False,field=field):
                p,_=QFileDialog.getOpenFileName(dialog,'Select engine executable','','Programs (*.exe *.bat *.cmd);;All files (*)')
                if p:field.setText(p)
            browse.clicked.connect(pick);row.addWidget(browse);form.addRow(name,row)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
        if dialog.exec()==QDialog.Accepted:
            self.engine_overrides={name:field.text().strip() for name,field in fields.items() if field.text().strip()}
            from PySide6.QtCore import QSettings
            QSettings('Govinde','Govinde Gene Editor').setValue('alignment_engine_paths',self.engine_overrides);self.invalidate()

    def render_result(self, *_):
        if not self.result: return
        colors = {"A":"#bde8cb","C":"#bfdcfa","G":"#f8e8a2","T":"#f5c8c8"}
        blocks=[]
        first = (self.page.value()-1)*400
        for start in range(first,min(first+400,len(self.result.rows[0])),80):
            blocks.append(f"Columns {start+1}–{min(start+80,len(self.result.rows[0]))}")
            for name,row in zip(self.result.names,self.result.rows):
                cells="".join(f'<span style="background:{colors.get(base, "#dddddd")};color:#182430">{base}</span>' for base in row[start:start+80])
                blocks.append(html.escape(name[:20]).ljust(22)+cells)
            blocks.append("Conserved".ljust(22)+self.result.conserved[start:start+80])
            blocks.append("Consensus".ljust(22)+self.result.consensus[start:start+80]+"\n")
        self.output.setHtml('<pre style="font-family:Consolas,monospace">'+"\n".join(blocks)+"</pre>")
    def save(self):
        if not self.result: return
        path,filt = QFileDialog.getSaveFileName(self,"Export alignment","alignment.fasta","Aligned FASTA (*.fasta);;Clustal (*.aln)")
        if not path:return
        try:
            if "Clustal" in filt:
                alignment=MultipleSeqAlignment([SeqRecord(Seq(row),id=f"{i+1}_{name.replace(chr(32), chr(95))}",description=name) for i,(name,row) in enumerate(zip(self.result.names,self.result.rows))])
                AlignIO.write(alignment,path,"clustal")
            else:
                with open(path,"w",encoding="utf-8") as stream:stream.write(self.result.fasta())
        except OSError as exc:QMessageBox.warning(self,"Cannot export",str(exc))
