"""Explicit chemistry editing and reviewed PCR/mutagenesis product proposals."""
from copy import deepcopy
from io import StringIO
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QWidget,QLabel,
    QComboBox,QLineEdit,QTextEdit,QSpinBox,QPushButton,QTabWidget,QTableWidget,QTableWidgetItem,
    QHeaderView,QProgressBar,QMessageBox,QScrollArea)
from PySide6.QtCore import Signal
from core.sequence import Sequence
from ui.analysis_job import AnalysisJob


class ChemistryDialog(QDialog):
    def __init__(self,core,parent=None):
        super().__init__(parent);self.core=core;self.source=core.sequence
        self.snapshot=self.source.seq if self.source else None
        self.setWindowTitle("DNA Preparation and End Chemistry");self.resize(600,540)
        from core.chemistry import validate_chemistry
        values=validate_chemistry(self.source.chemistry if self.source else {})
        layout=QVBoxLayout(self);info=QLabel("Record known preparation; unknown is not treated as unmethylated. Methylation declarations apply to the whole molecule. Hemi-methylation and individual modified bases are not modeled. End fields describe linear molecules; tails are entered physically 5′→3′.")
        info.setWordWrap(True);layout.addWidget(info);form=QFormLayout();layout.addLayout(form);self.fields={}
        for key,label in (("dam","Fully Dam methylated"),("dcm","Fully Dcm methylated"),("cpg","Fully CpG methylated"),("left_phosphate","Left-end 5′ phosphate"),("right_phosphate","Right-end 5′ phosphate")):
            w=QComboBox();w.addItems(["unknown","yes","no"]);w.setCurrentText(values[key]);self.fields[key]=w;form.addRow(label,w)
        for side in ("left","right"):
            kind=QComboBox();kind.addItems(["unknown","blunt","5prime","3prime"]);kind.setCurrentText(values[side+"_type"])
            tail=QLineEdit(values[side+"_overhang"]);form.addRow(side.title()+" end type",kind);form.addRow(side.title()+" physical overhang",tail)
            self.fields[side+"_type"]=kind;self.fields[side+"_overhang"]=tail
        self.status=QLabel("Saved only in native .gge; other format exports do not retain these declarations.");self.status.setWordWrap(True);layout.addWidget(self.status)
        row=QHBoxLayout();apply=QPushButton("Apply Preparation");apply.clicked.connect(self.apply);row.addWidget(apply)
        close=QPushButton("Close");close.clicked.connect(self.accept);row.addWidget(close);layout.addLayout(row)

    def apply(self):
        from core.chemistry import validate_chemistry
        from core.commands import DocumentCommand
        try:
            if self.source is None or self.core.sequence is not self.source or self.core.seq_str!=self.snapshot:raise ValueError("DNA source changed; close and reopen preparation settings")
            values={key:(w.currentText() if isinstance(w,QComboBox) else w.text().strip().upper()) for key,w in self.fields.items()}
            values=validate_chemistry(values)
            self.core.do(DocumentCommand("chemistry","Update declared DNA preparation",lambda s:setattr(s,"chemistry",deepcopy(values))))
            self.status.setText("Preparation recorded. Undo restores previous values. Restriction-site counts update using the supported methylation rules; other responses remain unknown.")
        except ValueError as exc:self.status.setText(str(exc))


class MolecularToolsDialog(QDialog):
    product_requested=Signal(object)

    def __init__(self,core,parent=None,initial=0):
        super().__init__(parent);self.core=core;self.product=None;self.candidates=[];self.snapshot=None
        self.setWindowTitle("PCR, Mutagenesis and Primer Analysis");self.resize(1000,800)
        layout=QVBoxLayout(self);self.reference=QLabel();layout.addWidget(self.reference)
        self.tabs=QTabWidget();layout.addWidget(self.tabs)
        self.pages=[]
        for title in ("Overlap-extension PCR","Primer-directed PCR","Defined mutation","Silent site editing","Primer analysis"):
            page=QWidget();form=QFormLayout(page);self.pages.append(form)
            scroll=QScrollArea();scroll.setWidgetResizable(True);scroll.setWidget(page);self.tabs.addTab(scroll,title)
        def spin(form,label,lo,hi,value):
            w=QSpinBox();w.setRange(lo,hi);w.setValue(value);form.addRow(label,w);return w
        def text(form,label):
            w=QLineEdit();form.addRow(label,w);return w
        form=self.pages[0];self.fragments=QTextEdit();self.fragments.setPlaceholderText("Paste 2–20 ordered PCR fragments as FASTA. Each shared terminal overlap must already be present.")
        self.fragments.setMaximumHeight(150);form.addRow("Prepared fragment sequences",self.fragments)
        self.minimum=spin(form,"Minimum exact overlap",12,100,15)
        form=self.pages[1];self.forward=text(form,"Forward primer 5′→3′");self.reverse=text(form,"Reverse primer 5′→3′")
        self.af=spin(form,"Forward annealing length (0 = full primer)",0,200,0)
        self.ar=spin(form,"Reverse annealing length (0 = full primer)",0,200,0)
        self.mismatches=spin(form,"Maximum mismatches per annealing segment",0,5,2)
        self.anchor=spin(form,"Exact 3′ anchor length",8,30,12)
        form=self.pages[2];self.start=spin(form,"Replace from base (1-based)",1,1_000_001,1)
        self.end=spin(form,"Through base (inclusive; start−1 inserts)",0,1_000_000,1)
        self.replacement=text(form,"Replacement DNA (empty = deletion)");self.flank=spin(form,"Mutation-spanning primer flank",15,40,20)
        info=QLabel("Creates a desired mutant sequence and complementary primer proposal. It does not simulate a kit-specific amplification/ligation reaction.");info.setWordWrap(True);form.addRow(info)
        form=self.pages[3];self.cds=QComboBox();form.addRow("Coding feature",self.cds)
        from restriction.enzyme_db import enzyme_names
        self.enzyme=QComboBox();self.enzyme.addItems(enzyme_names());self.enzyme.setCurrentText("EcoRI");form.addRow("Restriction enzyme",self.enzyme)
        self.action=QComboBox();self.action.addItems(["Add","Remove"]);form.addRow("Site change",self.action)
        self.max_codons=spin(form,'Maximum synonymous codons',1,3,2)
        info=QLabel('Searches up to three synonymous codons in a contiguous CDS up to 200 codons, in DNA up to 20 kb. Every annotated CDS translation must remain unchanged. Motif-directed search is bounded to 5,000 proposals and 50 results; no result does not establish that no solution exists.');info.setWordWrap(True);form.addRow(info)
        form=self.pages[4];self.oligo=text(form,"Primer annealing segment (IUPAC allowed)");self.partner=text(form,"Optional partner primer");self.tail=text(form,"Unambiguous 5′ cloning tail")
        self.tm=spin(form,"Annealing Tm target (°C)",45,75,60)
        info=QLabel("Up to 256 degenerate variants and 1,024 dimer pairs. Primer3 thermodynamic structures require full oligos ≤60 nt. Larger oligos receive Tm ranges with structures explicitly unavailable.");info.setWordWrap(True);form.addRow(info)
        row=QHBoxLayout();self.calculate=QPushButton("Calculate Preview");self.calculate.clicked.connect(self.run);row.addWidget(self.calculate)
        self.cancel=QPushButton("Cancel Calculation");self.cancel.clicked.connect(self.cancel_job);self.cancel.setEnabled(False);row.addWidget(self.cancel)
        self.open=QPushButton("Open Proposed Product");self.open.clicked.connect(self.open_product);self.open.setEnabled(False);row.addWidget(self.open);layout.addLayout(row)
        guide=QPushButton("Workflow Guide…");guide.clicked.connect(self.show_guide);row.addWidget(guide)
        self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();layout.addWidget(self.progress)
        self.results=QTableWidget(0,4);self.results.setHorizontalHeaderLabels(["Codon","Base changes","Sites before","Sites after"])
        self.results.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch);self.results.setEditTriggers(QTableWidget.NoEditTriggers)
        self.results.setMaximumHeight(160);self.results.setSelectionBehavior(QTableWidget.SelectRows);self.results.currentCellChanged.connect(self.select_candidate);layout.addWidget(self.results)
        self.report=QTextEdit();self.report.setReadOnly(True);layout.addWidget(self.report,1)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.report.setPlainText);self.job.busy_changed.connect(self.busy)
        for widget in self.findChildren(QLineEdit):widget.textChanged.connect(self.invalidate)
        for widget in self.findChildren(QSpinBox):widget.valueChanged.connect(self.invalidate)
        for widget in self.findChildren(QComboBox):widget.currentIndexChanged.connect(self.invalidate)
        self.fragments.textChanged.connect(self.invalidate);self.tabs.currentChanged.connect(self.invalidate)
        core.subscribe("sequence_loaded",self.source_changed);core.subscribe("sequence_edited",self.source_changed)
        self.finished.connect(self.cleanup);self.source_changed();self.tabs.setCurrentIndex(initial)

    def busy(self,active):
        self.calculate.setEnabled(not active);self.cancel.setEnabled(active);self.progress.setVisible(active)

    def show_guide(self):
        from ui.cloning_workflow import CloningWorkflow
        CloningWorkflow._show_guide(self)

    def source_changed(self,*_):
        self.invalidate();self.snapshot=self.core.sequence.to_dict() if self.core.sequence else None
        self.reference.setText(f"Reference: {self.core.sequence.name} · {self.core.seq_len:,} bp" if self.core.sequence else "No reference loaded")
        self.cds.blockSignals(True);self.cds.clear()
        if self.core.sequence:
            for i,f in enumerate(self.core.sequence.features):
                if f.type.upper()=="CDS":self.cds.addItem(f.label,i)
            self.start.setMaximum(self.core.seq_len+1);self.end.setMaximum(self.core.seq_len)
        self.cds.blockSignals(False)

    def invalidate(self,*_):
        if hasattr(self,"job"):self.job.cancel()
        self.product=None;self.candidates=[];self.open.setEnabled(False);self.results.setRowCount(0)
        self.report.setPlainText("Inputs changed. Calculate a new preview.")

    def cancel_job(self):self.invalidate();self.report.setPlainText("Calculation canceled.")

    def cleanup(self,*_):
        self.job.cancel();self.core.unsubscribe("sequence_loaded",self.source_changed);self.core.unsubscribe("sequence_edited",self.source_changed)

    def run(self):
        self.invalidate()
        try:
            index=self.tabs.currentIndex();action=("overlap","primer_pcr","mutation","silent","primer_analysis")[index]
            if index in (1,2,3) and not self.snapshot:raise ValueError("Open a reference DNA document first")
            if index==0:
                from Bio import SeqIO
                raw=self.fragments.toPlainText()
                if len(raw)>1_000_000:raise ValueError("FASTA input is too large")
                parts=[(r.id,str(r.seq)) for r in SeqIO.parse(StringIO(raw),"fasta")]
                kw=dict(parts=parts,minimum=self.minimum.value())
            elif index==1:kw=dict(forward=self.forward.text(),reverse=self.reverse.text(),anneal_forward=self.af.value() or None,anneal_reverse=self.ar.value() or None,max_mismatches=self.mismatches.value(),anchor=self.anchor.value())
            elif index==2:kw=dict(start=self.start.value()-1,end=self.end.value(),replacement=self.replacement.text(),flank=self.flank.value())
            elif index==3:
                if self.cds.currentData() is None:raise ValueError("Select an annotated coding feature")
                kw=dict(feature_index=self.cds.currentData(),enzyme=self.enzyme.currentText(),action=self.action.currentText(),max_codons=self.max_codons.value())
            else:kw=dict(sequence=self.oligo.text(),partner=self.partner.text(),tail=self.tail.text(),target_tm=self.tm.value())
            self.job.start("molecular_tools",action=action,sequence=self.snapshot,parameters=kw)
            self.report.setPlainText("Calculating locally…")
        except ValueError as exc:self.report.setPlainText(str(exc))

    def completed(self,result):
        if "candidates" in result:
            self.candidates=result["candidates"];self.results.setRowCount(len(self.candidates))
            for r,c in enumerate(self.candidates):
                changes=', '.join(f"{pos}:{a}→{b}" for pos,a,b in c['changes'])
                for col,value in enumerate((c['codon'],changes,c['sites_before'],c['sites_after'])):self.results.setItem(r,col,QTableWidgetItem(str(value)))
            self.report.setPlainText(f"{len(self.candidates)} candidates. Select one to review. Search is bounded to {self.max_codons.value()} synonymous codons, 5,000 proposals and 50 results. Unannotated biological/regulatory effects are not assessed.")
        else:
            self.product=Sequence.from_dict(result['sequence']) if 'sequence' in result else None
            self.report.setPlainText(result['report']);self.open.setEnabled(self.product is not None)

    def select_candidate(self,row,*_):
        if not 0<=row<len(self.candidates):return
        c=self.candidates[row];product=Sequence.from_dict(self.snapshot);product._invalidate_preparation();product.seq=c['sequence'];product.name+="_silent_site_proposal"
        changes=', '.join(f"{pos}:{a}→{b}" for pos,a,b in c['changes'])
        product.comments=f"Silent {self.enzyme.currentText()} site {self.action.currentText().lower()} proposal: {changes}. All annotated CDS translations were compared and preserved; unannotated/regulatory effects and experimental success are not assessed."
        self.product=product;self.report.setPlainText(product.comments);self.open.setEnabled(True)

    def open_product(self):
        current=self.core.sequence.to_dict() if self.core.sequence else None
        if current!=self.snapshot:self.invalidate();return
        if self.product:
            from core.experiment_history import link_product
            product=self.product.clone();link_product(self.core,product,self.report.toPlainText().splitlines()[0],kind='proposal')
            self.product_requested.emit(product)
