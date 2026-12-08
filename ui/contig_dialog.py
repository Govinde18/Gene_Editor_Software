"""Review contig consensus together with retained aligned read evidence."""
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QPushButton,QLabel,QTextEdit,QSpinBox,QDoubleSpinBox,QCheckBox,QFileDialog,QComboBox
from PySide6.QtCore import Signal
from core.sequence import Sequence
from ui.analysis_job import AnalysisJob


class ContigDialog(QDialog):
    sequence_requested=Signal(object);alignment_requested=Signal(object)
    def __init__(self,parent=None):
        super().__init__(parent);self.setWindowTitle('Assemble Sequencing Reads');self.resize(1050,760);self.reads=[];self.result=None
        layout=QVBoxLayout(self);note=QLabel('Assemble overlapping FASTA/FASTQ or Sanger calls locally. Review unresolved bases and conflicting peaks before accepting consensus. Repeats or ambiguous overlap paths may remain as separate contigs.');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();load=QPushButton('Load Reads…');load.clicked.connect(self.load);row.addWidget(load)
        self.minimum=QSpinBox();self.minimum.setRange(15,1000);self.minimum.setValue(40);row.addWidget(QLabel('Minimum overlap'));row.addWidget(self.minimum)
        self.identity=QDoubleSpinBox();self.identity.setRange(.8,1);self.identity.setSingleStep(.01);self.identity.setValue(.95);row.addWidget(QLabel('Identity'));row.addWidget(self.identity)
        self.quality=QSpinBox();self.quality.setRange(0,60);self.quality.setValue(20);row.addWidget(QLabel('Trim Q'));row.addWidget(self.quality)
        self.reverse=QCheckBox('Try reverse complements');self.reverse.setChecked(True);row.addWidget(self.reverse);layout.addLayout(row)
        self.input=QTextEdit();self.input.setPlaceholderText('Paste multi-record FASTA, or load FASTQ / AB1 / SCF / native trace files.');self.input.setMaximumHeight(200);layout.addWidget(self.input)
        row=QHBoxLayout();run=QPushButton('Assemble');run.clicked.connect(self.run);row.addWidget(run);cancel=QPushButton('Cancel');row.addWidget(cancel);self.contig=QComboBox();row.addWidget(self.contig,1)
        for label,slot in [('Open Consensus',self.open_consensus),('Review Read Alignment',self.open_alignment)]:b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row);self.output=QTextEdit();self.output.setReadOnly(True);layout.addWidget(self.output,1);self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.status.setText);cancel.clicked.connect(self.job.cancel);self.finished.connect(lambda *_:self.job.cancel());self.contig.currentIndexChanged.connect(self.render)
        self.input.textChanged.connect(self.invalidate)
        for spin in (self.minimum,self.identity,self.quality):spin.valueChanged.connect(self.invalidate)
        self.reverse.toggled.connect(self.invalidate)
    def invalidate(self,*_):self.job.cancel();self.result=None;self.contig.clear();self.output.clear()
    def load(self):
        from pathlib import Path
        from Bio import SeqIO
        from core.chromatogram import load_chromatogram
        paths,_=QFileDialog.getOpenFileNames(self,'Load sequencing reads','','Reads (*.fa *.fasta *.fna *.fastq *.fq *.ab1 *.abi *.scf *.ggetrace)')
        if not paths:return
        records=[]
        try:
            for path in paths:
                p=Path(path)
                if p.stat().st_size>20000000:raise ValueError('Read file exceeds 20 MB')
                if p.suffix.lower() in ('.ab1','.abi','.scf','.ggetrace'):
                    t=load_chromatogram(path);records.append(dict(name=t.name,sequence=t.sequence,qualities=t.qualities,trace_source=path))
                else:
                    for r in SeqIO.parse(p,'fastq' if p.suffix.lower() in ('.fastq','.fq') else 'fasta'):records.append(dict(name=r.id,sequence=str(r.seq),qualities=r.letter_annotations.get('phred_quality',[])))
            if len(records)>30:raise ValueError('Load at most 30 reads')
            self.input.setPlainText(''.join('>'+r['name']+'\n'+r['sequence']+'\n' for r in records));self.reads=records
            self.status.setText('Loaded calls and available qualities. Editing pasted sequences discards the loaded quality association.')
        except (ValueError,OSError) as exc:self.status.setText(str(exc))
    def run(self):
        from ui.coverage_dialog import parse_reads
        try:
            names,sequences=parse_reads(self.input.toPlainText());stored={(r['name'],r['sequence']):r for r in self.reads}
            records=[stored.get((n,s),dict(name=n,sequence=s)) for n,s in zip(names,sequences)]
            self.invalidate();self.status.setText('Assembling in a local calculation process…');self.job.start('contigs',reads=records,min_overlap=self.minimum.value(),min_identity=self.identity.value(),trim_quality=self.quality.value(),auto_reverse=self.reverse.isChecked())
        except ValueError as exc:self.status.setText(str(exc))
    def completed(self,result):
        self.result=result;self.contig.blockSignals(True);self.contig.clear()
        for c in result['contigs']:self.contig.addItem(f"{c['name']} · {len(c['consensus'])} bp · {len(c['names'])} reads")
        self.contig.blockSignals(False);self.render();self.status.setText('; '.join(result['warnings']+result['excluded']))
    def render(self,*_):
        if not self.result or self.contig.currentIndex()<0:return
        c=self.result['contigs'][self.contig.currentIndex()];self.output.setPlainText('>'+c['name']+'\n'+c['consensus']+'\n\nConflicting columns (1-based): '+', '.join(str(p+1) for p in c['differences'])+'\n\n'+self.result['method'])
    def open_consensus(self):
        if self.result and self.contig.currentIndex()>=0:
            c=self.result['contigs'][self.contig.currentIndex()];self.sequence_requested.emit(Sequence(name=c['name'],seq=c['consensus'],topology='linear',comments=self.result['method']+'\nSource reads: '+', '.join(c['names'])+'\nReview the saved read-evidence alignment; consensus has not been experimentally validated.'))
    def open_alignment(self):
        if self.result and self.contig.currentIndex()>=0:self.alignment_requested.emit(self.result['contigs'][self.contig.currentIndex()]['alignment'])
