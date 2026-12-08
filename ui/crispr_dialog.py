"""PAM-guided design with local, provenance-labelled published model scores."""
import json,hashlib
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QSpinBox,QComboBox,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QTextEdit,QFileDialog
from PySide6.QtCore import Signal
from core.features import Feature
from core.commands import DocumentCommand
from ui.analysis_job import AnalysisJob


class CRISPRDialog(QDialog):
    position_requested=Signal(object)
    def __init__(self,core,parent=None):
        super().__init__(parent);self.core=core;self.result=None;self.backgrounds=None;self.setWindowTitle('CRISPR Guide Design');self.resize(1200,780)
        layout=QVBoxLayout(self);note=QLabel('Local analysis only. CRISPRscan is a SpCas9 NGG/T7 model trained on zebrafish; its score is not a universal activity guarantee. MIT specificity is calculated only over the supplied sequence set, not an unsearched genome.');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();self.pam=QLineEdit('NGG');self.pam.setMaximumWidth(100);row.addWidget(QLabel('PAM'));row.addWidget(self.pam)
        self.length=QSpinBox();self.length.setRange(17,30);self.length.setValue(20);row.addWidget(QLabel('Guide length'));row.addWidget(self.length)
        self.side=QComboBox();self.side.addItems(['3′ PAM','5′ PAM']);row.addWidget(self.side)
        self.mismatches=QSpinBox();self.mismatches.setRange(0,4);self.mismatches.setValue(3);row.addWidget(QLabel('Local mismatches'));row.addWidget(self.mismatches)
        for label,slot in [('Load Background FASTA…',self.load_background),('Find Guides',self.run)]:b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        cancel=QPushButton('Cancel');row.addWidget(cancel);layout.addLayout(row)
        self.table=QTableWidget(0,9);self.table.setHorizontalHeaderLabels(['Guide 5′→3′','PAM','Strand','Coordinates','GC %','CRISPRscan (T7)','Local MIT specificity','Local alternatives','Poly-T']);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);layout.addWidget(self.table,1)
        self.details=QTextEdit();self.details.setReadOnly(True);self.details.setMaximumHeight(180);layout.addWidget(self.details)
        row=QHBoxLayout()
        for label,slot in [('Add Selected Guides as Features',self.annotate),('Export Analysis…',self.export),('Use Current Document Background',self.reset_background)]:b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row);self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.status.setText);cancel.clicked.connect(self.job.cancel);self.table.cellClicked.connect(self.selected)
        for control in (self.length,self.mismatches):control.valueChanged.connect(self.invalidate)
        self.side.currentIndexChanged.connect(self.invalidate);self.pam.textChanged.connect(self.invalidate)
        core.subscribe('sequence_loaded',self.source_changed);core.subscribe('sequence_edited',self.source_changed);self.finished.connect(self.cleanup)
    def cleanup(self,*_):self.job.cancel();self.core.unsubscribe('sequence_loaded',self.source_changed);self.core.unsubscribe('sequence_edited',self.source_changed)
    def source_changed(self,*_):
        if self.result and hashlib.sha256(self.core.seq_str.encode()).hexdigest()==self.result['reference_sha256']:return
        self.invalidate()
    def invalidate(self,*_):self.job.cancel();self.result=None;self.table.setRowCount(0);self.details.clear()
    def reset_background(self):self.backgrounds=None;self.invalidate();self.status.setText('The current document will be used as the local background.')
    def load_background(self):
        from pathlib import Path
        from Bio import SeqIO
        path,_=QFileDialog.getOpenFileName(self,'Choose local reference sequences','','FASTA (*.fa *.fasta *.fna)')
        if path:
            try:
                if Path(path).stat().st_size>10000000:raise ValueError('Background FASTA exceeds 10 MB')
                records=[dict(name=r.id,sequence=str(r.seq).upper(),circular=False) for r in SeqIO.parse(path,'fasta')]
                if not records or len(records)>10 or sum(len(r['sequence']) for r in records)>2000000:raise ValueError('Use 1–10 local background records up to 2 million total bases')
                self.invalidate();self.backgrounds=records;self.status.setText(f'Loaded {len(records)} local reference records. No genome completeness is assumed.')
            except (ValueError,OSError) as exc:self.status.setText(str(exc))
    def run(self):
        self.invalidate()
        if self.core.sequence is None:self.status.setText('Open a DNA document first.');return
        self.status.setText('Discovering and scoring guides locally…');self.job.start('crispr',sequence=self.core.seq_str,pam=self.pam.text().upper(),guide_length=self.length.value(),pam_side='3prime' if self.side.currentIndex()==0 else '5prime',circular=self.core.sequence.is_circular,backgrounds=self.backgrounds,max_mismatches=self.mismatches.value())
    def completed(self,result):
        self.result=result;self.table.setRowCount(len(result['guides']))
        for row,g in enumerate(result['guides']):
            cells=(g['sequence'],g['pam'],'+' if g['strand']==1 else '−',', '.join(f'{a+1}–{b}' for a,b in g['parts']),f"{g['gc']:.1f}",f"{g['crisprscan']:.3f}" if g['crisprscan'] is not None else 'N/A',f"{g['local_specificity']:.3f}" if g.get('local_specificity') is not None else 'Not scored',str(sum(g.get('local_counts',{}).values())) if 'local_counts' in g else 'Not searched','Yes' if g['poly_t'] else '')
            for col,value in enumerate(cells):self.table.setItem(row,col,QTableWidgetItem(value))
        self.status.setText(result['scope']+(' Discovery stopped at 5,000 guides.' if result['truncated'] else ''))
    def selected(self,row,*_):
        if not self.result or not 0<=row<len(self.result['guides']):return
        g=self.result['guides'][row];self.position_requested.emit(g['parts']);self.details.setPlainText(json.dumps(dict(guide=g,models=self.result['models']),indent=2))
    def annotate(self):
        if not self.result or self.result['reference_sha256']!=hashlib.sha256(self.core.seq_str.encode()).hexdigest():self.status.setText('Run analysis on the current DNA first.');return
        selected=[self.result['guides'][i.row()] for i in self.table.selectionModel().selectedRows()]
        if not selected or len(selected)>100:self.status.setText('Select 1–100 guides to annotate.');return
        features=[Feature(name='gRNA '+g['id'][:6],type='misc_RNA',start=g['start'],end=g['end'],strand=g['strand'],parts=g['parts'] if len(g['parts'])>1 else [],qualifiers={'guide_sequence':g['sequence'],'PAM':g['pam'],'inference':'local PAM discovery; predicted model scores, not experimentally validated'},notes=json.dumps(dict(crisprscan=g['crisprscan'],local_specificity=g.get('local_specificity'),models=self.result['models']),separators=(',',':'))) for g in selected]
        self.core.do(DocumentCommand('feature','Add reviewed CRISPR guide annotations',lambda seq:seq.features.extend(features)));self.status.setText(f'Added {len(features)} guide annotations; Undo restores the previous features.')
    def export(self):
        if not self.result:return
        path,_=QFileDialog.getSaveFileName(self,'Export guide analysis','guides.json','Analysis JSON (*.json)')
        if path:
            try:
                from core.protein import _atomic_text
                _atomic_text(path,json.dumps(self.result,indent=2))
            except OSError as exc:self.status.setText(str(exc))
