"""RNA editing, explicit DNA conversions and local secondary-structure review."""
from types import SimpleNamespace
from copy import deepcopy
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QSplitter,QLineEdit,QTextEdit,QLabel,QPushButton,
    QComboBox,QDoubleSpinBox,QCheckBox,QWidget,QFileDialog,QMessageBox)
from PySide6.QtCore import Qt,Signal,QPointF
from PySide6.QtGui import QPainter,QPen,QColor,QPainterPath,QShortcut,QKeySequence,QTextCursor
from core.rna import RNARecord,normalize_rna,save_rna,paired_positions
from core.sequence import Sequence
from ui.analysis_job import AnalysisJob
import ui.theme as theme


class RNAStructureCanvas(QWidget):
    position_selected=Signal(int)
    def __init__(self):
        super().__init__();self.analysis={};self.selected=-1;self.setMinimumSize(350,220)
        self.setToolTip('Click along the horizontal axis to select an RNA base. Arc opacity represents pairing probability when available.')
        theme.subscribe(self.update)
    def mousePressEvent(self,event):
        if self.analysis and event.button()==Qt.LeftButton:
            n=len(self.analysis['structure']);self.selected=max(0,min(n-1,round((event.position().x()-20)/max(1,self.width()-40)*(n-1))))
            self.position_selected.emit(self.selected);self.update()
    def paintEvent(self,event):
        p=QPainter(self);p.setRenderHint(QPainter.Antialiasing);p.fillRect(self.rect(),QColor(theme.c('bg')))
        if not self.analysis:
            p.setPen(QColor(theme.c('text_dim')));p.drawText(self.rect(),Qt.AlignCenter,'Calculate a structure to review base-pair arcs');return
        n=len(self.analysis['structure']);width=self.width()-40;base=self.height()-35
        p.setPen(QPen(QColor(theme.c('text_dim')),1));p.drawLine(20,base,self.width()-20,base)
        probabilities={(a,b):v for a,b,v in self.analysis.get('pair_probabilities',[])}
        for a,b in paired_positions(self.analysis['structure']):
            x1,x2=20+width*a/max(1,n-1),20+width*b/max(1,n-1);height=min(base-35,(x2-x1)*.6)
            color=QColor(theme.c('accent'));color.setAlpha(int(80+175*probabilities.get((a,b),0 if 'pair_probabilities' in self.analysis else 1)))
            p.setPen(QPen(color,1.5));path=QPainterPath(QPointF(x1,base));path.cubicTo(x1,base-height,x2,base-height,x2,base);p.drawPath(path)
        p.setPen(QColor(theme.c('text')));p.drawText(20,self.height()-12,'1');p.drawText(self.width()-50,self.height()-12,str(n))
        p.drawText(20,20,f"{self.analysis['engine']} · MFE {self.analysis['mfe_kcal_mol']:.2f} kcal/mol")
        if 0<=self.selected<n:
            x=20+width*self.selected/max(1,n-1);p.setPen(QPen(QColor(theme.c('text')),2));p.drawLine(int(x),base-8,int(x),base+5)
            p.drawText(20,40,f'Selected base {self.selected+1}')


class RNAWorkspace(QDialog):
    saved=Signal();closing=Signal();changed=Signal();dna_requested=Signal(object);protein_requested=Signal(object)
    _rna_document=True
    def __init__(self,record,parent=None,path=None):
        super().__init__(parent);self.setWindowTitle('RNA Document');self.resize(1050,800);self._closed_document=False
        self.document=SimpleNamespace(record=record,path=path,dirty=path is None);self._saved=deepcopy(record) if path else None
        layout=QVBoxLayout(self);row=QHBoxLayout();self.name=QLineEdit(record.name);row.addWidget(self.name)
        for title,slot in [('Save RNA…',self.save),('Export FASTA…',self.export_fasta),('Reverse Complement',self.reverse),('Make cDNA',self.make_dna),('Make Protein',self.make_protein)]:
            b=QPushButton(title);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row);self.text=QTextEdit();self.text.setFont(theme.mono_font(10));self.text.setPlainText(record.sequence);self.text.setMaximumHeight(150);layout.addWidget(self.text)
        row=QHBoxLayout();row.addWidget(QLabel('Temperature:'));self.temperature=QDoubleSpinBox();self.temperature.setRange(0,100);self.temperature.setValue(record.analysis.get('temperature_c',37));self.temperature.setSuffix(' °C');row.addWidget(self.temperature)
        row.addWidget(QLabel('Salt:'));self.salt=QDoubleSpinBox();self.salt.setDecimals(3);self.salt.setRange(.01,2);self.salt.setValue(record.analysis.get('salt_m',1.021));self.salt.setSuffix(' M');row.addWidget(self.salt)
        self.ensemble=QCheckBox('Ensemble / pair probabilities');self.ensemble.setChecked('pair_probabilities' in record.analysis if record.analysis else True);row.addWidget(self.ensemble)
        fold=QPushButton('Predict Structure');fold.clicked.connect(self.fold);row.addWidget(fold);cancel=QPushButton('Cancel');cancel.clicked.connect(self.cancel);row.addWidget(cancel);layout.addLayout(row)
        from core.distribution_profile import rna_folding_available
        if not rna_folding_available():
            fold.setEnabled(False);fold.setToolTip('New RNA folding is unavailable in this distribution. Saved structures can still be opened.')
            notice=QLabel('RNA editing and saved structures are available. New structure prediction is not included in this build.');notice.setWordWrap(True);layout.addWidget(notice)
        split=QSplitter(Qt.Vertical);self.canvas=RNAStructureCanvas();self.canvas.analysis=record.analysis;split.addWidget(self.canvas)
        self.canvas.position_selected.connect(self.select_base)
        self.report=QTextEdit();self.report.setReadOnly(True);self.report.setFont(theme.mono_font(9));split.addWidget(self.report);layout.addWidget(split,1)
        self.notes=QTextEdit();self.notes.setMaximumHeight(75);self.notes.setPlainText(record.notes);layout.addWidget(self.notes)
        row=QHBoxLayout();self.frame=QComboBox();self.frame.addItems(['+1','+2','+3','-1','-2','-3']);row.addWidget(self.frame)
        export=QPushButton('Export Structure / Figure…');export.clicked.connect(self.export_structure);row.addWidget(export);layout.addLayout(row)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.report.setPlainText)
        QShortcut(QKeySequence.Save,self,activated=self.save)
        self.text.textChanged.connect(self.edited);self.name.textChanged.connect(self.edited);self.notes.textChanged.connect(self.edited)
        for w in (self.temperature,self.salt):w.valueChanged.connect(self.parameters_changed)
        self.ensemble.toggled.connect(self.parameters_changed);self._show_analysis()

    def select_base(self,position):
        positions=[i for i,c in enumerate(self.text.toPlainText()) if not c.isspace()]
        if not 0<=position<len(positions):return
        cursor=self.text.textCursor();cursor.setPosition(positions[position]);cursor.setPosition(positions[position]+1,QTextCursor.KeepAnchor);self.text.setTextCursor(cursor);self.text.setFocus()

    def _record(self):return RNARecord(self.name.text().strip() or 'RNA',self.text.toPlainText(),self.notes.toPlainText(),deepcopy(self.canvas.analysis))
    def edited(self):
        self.job.cancel()
        try:
            seq=normalize_rna(self.text.toPlainText())
            if seq!=self.document.record.sequence:self.canvas.analysis={};self.canvas.update();self.report.clear()
            self.document.record=self._record();self.document.dirty=self.document.record!=self._saved
        except ValueError as exc:self.document.dirty=True;self.report.setPlainText(str(exc))
        self.changed.emit()
    def parameters_changed(self,*_):self.job.cancel();self.canvas.analysis={};self.canvas.update();self.edited()
    def fold(self):
        try:
            self.document.record=self._record();self.job.start('rna_fold',sequence=self.document.record.sequence,temperature=self.temperature.value(),salt_m=self.salt.value(),ensemble=self.ensemble.isChecked())
            self.report.setPlainText('Predicting locally…')
        except ValueError as exc:self.report.setPlainText(str(exc))
    def cancel(self):self.job.cancel();self.report.setPlainText('Structure calculation canceled.')
    def completed(self,result):self.canvas.analysis=result;self.canvas.update();self.edited();self._show_analysis()
    def _show_analysis(self):
        a=self.canvas.analysis
        if a:self.report.setPlainText(a['structure']+f"\nMFE: {a['mfe_kcal_mol']:.2f} kcal/mol\n{a['model']}\nTemperature {a['temperature_c']:g} °C; salt {a['salt_m']:g} M.\n"+('Ensemble free energy: '+str(a.get('ensemble_free_energy'))+' kcal/mol\nCentroid: '+a.get('centroid','') if 'centroid' in a else 'MFE only')+'\nPredictions do not establish in-vivo folding, interactions, pseudoknots or experimental outcomes.')
        if a and a.get('pair_probabilities'):
            self.report.append('\nPair probabilities ≥0.01 (1-based; maximum 20,000 entries):\n'+'\n'.join(f'{i+1}\t{j+1}\t{prob:.4f}' for i,j,prob in a['pair_probabilities']))
    def reverse(self):
        try:new=normalize_rna(self.text.toPlainText()).translate(str.maketrans('ACGUNRYSWKMBDHV','UGCANYRSWMKVHDB'))[::-1];self.text.selectAll();self.text.insertPlainText(new)
        except ValueError as exc:self.report.setPlainText(str(exc))
    def make_dna(self):
        try:self.dna_requested.emit(Sequence(name=self.name.text()+'_cDNA',seq=normalize_rna(self.text.toPlainText()).replace('U','T'),topology='linear',description='Sequence conversion from RNA; reverse-transcription chemistry is not simulated'))
        except ValueError as exc:self.report.setPlainText(str(exc))
    def make_protein(self):
        from core.protein import translate_dna,ProteinRecord
        try:
            peptide,_=translate_dna(normalize_rna(self.text.toPlainText()).replace('U','T'),int(self.frame.currentText()))
            self.protein_requested.emit(ProteinRecord(name=self.name.text()+'_protein',sequence=peptide,origin='Standard-code RNA frame translation'))
        except ValueError as exc:self.report.setPlainText(str(exc))
    def save(self):
        path=self.document.path
        if not path:path,_=QFileDialog.getSaveFileName(self,'Save RNA',self.name.text()+'.ggrna','Native RNA (*.ggrna)')
        if not path:return False
        if not path.lower().endswith('.ggrna'):path+='.ggrna'
        try:
            record=self._record();save_rna(record,path);self.document.record=record;self.document.path=path;self._saved=deepcopy(record);self.document.dirty=False;self.saved.emit();return True
        except (ValueError,OSError) as exc:self.report.setPlainText(str(exc));return False
    def export_fasta(self):
        from core.protein import _atomic_text
        path,_=QFileDialog.getSaveFileName(self,'Export RNA FASTA','rna.frn','RNA FASTA (*.frn)')
        if path:
            try:r=self._record();_atomic_text(path,'>'+r.name.replace('\n',' ').replace('\r',' ')+'\n'+r.sequence+'\n')
            except (ValueError,OSError) as exc:self.report.setPlainText(str(exc))
    def export_structure(self):
        from core.protein import _atomic_text
        if not self.canvas.analysis:return
        path,_=QFileDialog.getSaveFileName(self,'Export RNA structure','structure.dbn','Dot-bracket (*.dbn);;Analysis (*.json);;Vector figure (*.svg *.pdf)')
        if path:
            try:
                if path.lower().endswith(('.svg','.pdf')):
                    from ui.publication_export import export_widget
                    export_widget(self.canvas,path,1600,900,300)
                else:
                    import json
                    _atomic_text(path,json.dumps(self.canvas.analysis,indent=2) if path.lower().endswith('.json') else '>'+self.name.text()+'\n'+normalize_rna(self.text.toPlainText())+'\n'+self.canvas.analysis['structure']+'\n')
            except (ValueError,OSError) as exc:self.report.setPlainText(str(exc))
    def maybe_save(self):
        if self._closed_document:return True
        self.edited()
        if self.document.dirty:
            answer=QMessageBox.question(self,'Unsaved RNA','Save changes to this RNA document?',QMessageBox.Save|QMessageBox.Discard|QMessageBox.Cancel,QMessageBox.Save)
            if answer==QMessageBox.Cancel or (answer==QMessageBox.Save and not self.save()):return False
        return True
    def closeEvent(self,event):
        if not getattr(self,'_close_approved',False) and not self.maybe_save():event.ignore();return
        self.job.cancel();self._closed_document=True;self.closing.emit();event.accept()
