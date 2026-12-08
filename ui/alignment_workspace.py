"""Managed alignment documents with exact gapped-column navigation."""
from copy import deepcopy
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPlainTextEdit,QSpinBox,QPushButton,QFileDialog,QComboBox,QLineEdit,QInputDialog,QMessageBox,QApplication,QSplitter,QCheckBox)
from PySide6.QtCore import Signal,Qt,QTimer,QEvent
from PySide6.QtGui import QShortcut,QKeySequence,QTextCursor,QSyntaxHighlighter,QTextCharFormat,QColor
from core.alignment_io import write_alignment
from core.alignment_document import AlignmentDocument,validate_context
import ui.theme as theme


class AlignmentColors(QSyntaxHighlighter):
    def __init__(self,workspace):super().__init__(workspace.text.document());self.workspace=workspace;self.formats={}
    def highlightBlock(self,text):
        mapping=self.workspace._lines.get(self.currentBlock().blockNumber())
        if mapping is None:return
        row,left,prefix=mapping
        colors={'A':'#bde8cb','C':'#bfdcfa','G':'#f8e8a2','T':'#f5c8c8','U':'#f5c8c8'} if self.workspace.data['molecule']!='protein' else {a:c for group,c in [('AVILM','#bde8cb'),('DE','#f5c8c8'),('KRH','#bfdcfa'),('FWY','#e2cff5'),('STNQ','#f8e8a2')] for a in group}
        first=len(text.encode('utf-16-le')[:prefix*2].decode('utf-16-le'))
        for i,symbol in enumerate(text[first:],prefix):
            color=colors.get(symbol,'#e0e0e0')
            if color not in self.formats:
                fmt=QTextCharFormat();fmt.setBackground(QColor(color));fmt.setForeground(QColor('#182430'));self.formats[color]=fmt
            self.setFormat(i,1,self.formats[color])
            column=left+i-prefix;qualities=self.workspace.data.get('read_qualities')
            if self.workspace.quality.isChecked() and qualities is not None and 0<=column<len(qualities[row]):
                score=qualities[row][column]
                if score is not None and score<self.workspace.threshold.value():
                    fmt=QTextCharFormat(self.formats[color]);fmt.setUnderlineStyle(QTextCharFormat.WaveUnderline);fmt.setUnderlineColor(QColor('#c43c38'));self.setFormat(i,1,fmt)


class AlignmentWorkspace(QDialog):
    saved=Signal();closing=Signal();changed=Signal()
    _alignment_document=True
    def __init__(self,data,parent=None,path=None):
        super().__init__(parent);self.document=AlignmentDocument(data,path);self._closed_document=False;self._lines={};self._rendering=False;self._block_width=80
        self.setWindowTitle('Alignment Document');self.resize(1120,760)
        layout=QVBoxLayout(self);row=QHBoxLayout();self.name=QLineEdit(data.get('name','Alignment'));row.addWidget(self.name,1)
        for label,slot in [('Save',self.save),('Save As…',lambda:self.save(True)),('Convert / Export…',self.export),('Evidence PDF…',self.export_pdf)]:
            b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row);self.info=QLabel();self.info.setWordWrap(True);self.info.setTextFormat(Qt.PlainText);layout.addWidget(self.info)
        row=QHBoxLayout();self.molecule=QComboBox();self.molecule.addItems(['DNA','RNA','protein']);row.addWidget(self.molecule)
        self.undo_button=QPushButton('Undo');self.undo_button.clicked.connect(lambda:self.step(False));row.addWidget(self.undo_button)
        self.redo_button=QPushButton('Redo');self.redo_button.clicked.connect(lambda:self.step(True));row.addWidget(self.redo_button)
        rename=QPushButton('Rename Row…');rename.clicked.connect(self.rename_row);row.addWidget(rename)
        trim=QPushButton('Keep Selected Columns');trim.clicked.connect(self.trim);row.addWidget(trim)
        gaps=QPushButton('Remove All-Gap Columns');gaps.clicked.connect(self.remove_gaps);row.addWidget(gaps);layout.addLayout(row)
        row=QHBoxLayout();row.addWidget(QLabel('Row'));self.row=QComboBox();row.addWidget(self.row,1)
        self.start=QSpinBox();self.end=QSpinBox()
        for label,spin in [('First column',self.start),('Last column',self.end)]:row.addWidget(QLabel(label));row.addWidget(spin)
        select=QPushButton('Select');select.clicked.connect(self.select_range);row.addWidget(select)
        copy=QPushButton('Copy Columns');copy.clicked.connect(self.copy_columns);row.addWidget(copy);layout.addLayout(row)
        row=QHBoxLayout();row.addWidget(QLabel('Page (400 columns)'));self.page=QSpinBox();row.addWidget(self.page)
        row.addWidget(QLabel('Columns per block'));self.width_choice=QComboBox();self.width_choice.addItems(['Fit width','40','60','80','120']);row.addWidget(self.width_choice)
        self.evidence=QCheckBox('Evidence / Annotations');row.addWidget(self.evidence);self.quality=QCheckBox('Mark low Phred scores');row.addWidget(self.quality);self.threshold=QSpinBox();self.threshold.setRange(0,60);self.threshold.setValue(20);row.addWidget(self.threshold);row.addStretch();layout.addLayout(row)
        self.text=QPlainTextEdit();self.text.setReadOnly(True);self.text.setFont(theme.mono_font(10));self.text.setLineWrapMode(QPlainTextEdit.NoWrap)
        self.details=QPlainTextEdit();self.details.setReadOnly(True);self.details.setMinimumHeight(110);self.details.setMaximumHeight(240)
        self.split=QSplitter(Qt.Vertical);self.split.addWidget(self.text);self.split.addWidget(self.details);self.split.setSizes([500,160]);layout.addWidget(self.split,1)
        self.evidence.setChecked(any(k in data for k in ('stockholm','read_qualities','source_coordinates','row_descriptions','quarantined_metadata')));self.details.setVisible(self.evidence.isChecked());self.evidence.toggled.connect(self.details.setVisible)
        self.text.setStyleSheet(f'QPlainTextEdit {{font-family: "{theme.mono_font(10).family()}"; font-size: 10pt;}}')
        self.status=QLabel('Click a residue to inspect its alignment column and ungapped position. Edits do not recalculate alignment.');self.status.setWordWrap(True);self.status.setTextFormat(Qt.PlainText);layout.addWidget(self.status)
        self._resize_timer=QTimer(self);self._resize_timer.setSingleShot(True);self._resize_timer.setInterval(100);self._resize_timer.timeout.connect(self._reflow);self.text.viewport().installEventFilter(self)
        self.width_choice.currentIndexChanged.connect(self._reflow)
        self.colors=AlignmentColors(self);self.page.valueChanged.connect(self.refresh);self.text.cursorPositionChanged.connect(self.clicked)
        self.quality.toggled.connect(lambda *_:self.colors.rehighlight());self.threshold.valueChanged.connect(lambda *_:self.colors.rehighlight())
        self.molecule.currentTextChanged.connect(lambda v:self.edit(molecule=v));self.name.editingFinished.connect(self.commit_name)
        QShortcut(QKeySequence.Save,self,activated=self.save);QShortcut(QKeySequence.Undo,self,activated=lambda:self.step(False));QShortcut(QKeySequence.Redo,self,activated=lambda:self.step(True))
        self.sync()
    @property
    def data(self):return self.document.record
    def snapshot(self):
        data=deepcopy(self.data);data['workspace']=dict(row=max(0,self.row.currentIndex()),start=self.start.value()-1,end=max(self.start.value(),self.end.value()),evidence=self.evidence.isChecked(),quality=self.quality.isChecked(),quality_threshold=self.threshold.value(),block_columns=self.width_choice.currentText());return data
    def sync(self):
        self._rendering=True;n=len(self.data['rows'][0]);index=self.row.currentIndex()
        self.row.clear();self.row.addItems(self.data['names']);self.row.setCurrentIndex(max(0,min(index,self.row.count()-1)))
        self.name.setText(self.data.get('name','Alignment'));self.molecule.blockSignals(True);self.molecule.setCurrentText(self.data.get('molecule','DNA'));self.molecule.blockSignals(False)
        for spin in (self.start,self.end):spin.setRange(1,n)
        context=validate_context(self.data)
        if context:
            self.row.setCurrentIndex(context['row']);self.start.setValue(context['start']+1);self.end.setValue(context['end']);self.evidence.setChecked(context.get('evidence',self.evidence.isChecked()));self.quality.setChecked(context.get('quality',False));self.threshold.setValue(context.get('quality_threshold',20));self.width_choice.setCurrentText(context.get('block_columns','Fit width'))
        self.quality.setEnabled('read_qualities' in self.data);self.threshold.setEnabled('read_qualities' in self.data)
        self.page.blockSignals(True);self.page.setRange(1,(n+399)//400);self.page.blockSignals(False)
        self.undo_button.setEnabled(bool(self.document._undo));self.redo_button.setEnabled(bool(self.document._redo))
        self.info.setText(f"{len(self.data['rows'])} {self.data['molecule']} sequences · {n:,} alignment columns. Asterisks mark identical symbols; gaps/missing calls are excluded. Conversions may omit source-specific metadata.")
        if 'quarantined_metadata' in self.data:self.info.setText(self.info.text()+' UNVERIFIED optional metadata is retained as text and is not applied as quality or coordinates.')
        self.setWindowTitle(('* ' if self.document.dirty else '')+self.data.get('name','Alignment')+' — Alignment');self._rendering=False;self.refresh()
        if context:self.select_range()
        else:self.describe(max(0,self.row.currentIndex()),max(0,self.start.value()-1))
        self.changed.emit()
    def export_pdf(self):
        from ui.evidence_export import EvidenceExportDialog
        dialog=EvidenceExportDialog(self.data['names'],self.data['rows'],self.data.get('name','Alignment'),self.data['molecule'],self);dialog.exec();dialog.deleteLater()
    def refresh(self,*_):
        if self._rendering:return
        self._rendering=True;start=(self.page.value()-1)*400;end=min(start+400,len(self.data['rows'][0]));lines=[];self._lines={}
        self.text.ensurePolished();metrics=self.text.fontMetrics()
        self.text.setTabStopDistance(max(metrics.horizontalAdvance(name[:30]) for name in self.data['names'])+2*metrics.horizontalAdvance('A'))
        label_width=max(metrics.horizontalAdvance(name[:30]) for name in self.data['names'])+2*metrics.horizontalAdvance('A')
        self._block_width=(max(10,min(200,int((self.text.viewport().width()-label_width-24)/max(1,metrics.horizontalAdvance('A')))//10*10)) if self.width_choice.currentIndex()==0 else int(self.width_choice.currentText()))
        for left in range(start,end,self._block_width):
            right=min(left+self._block_width,end);lines.append(f'Columns {left+1}–{right}')
            for index,(name,seq) in enumerate(zip(self.data['names'],self.data['rows'])):
                label=name[:30]+'\t'
                self._lines[len(lines)]=(index,left,len(label.encode('utf-16-le'))//2);lines.append(label+seq[left:right])
            consensus=''.join('*' if len({r[i] for r in self.data['rows']})==1 and self.data['rows'][0][i] not in '-.?' else ' ' for i in range(left,right))
            lines.append('\t'+consensus);lines.append('')
        self.text.setPlainText('\n'.join(lines));self.colors.rehighlight();self._rendering=False
    def eventFilter(self,watched,event):
        if watched is self.text.viewport() and event.type()==QEvent.Resize:self._resize_timer.start()
        return super().eventFilter(watched,event)
    def _reflow(self,*_):
        if self._rendering:return
        scroll=self.text.verticalScrollBar().value();self.refresh();self.select_range();self.text.verticalScrollBar().setValue(scroll)

    def clicked(self):
        if self._rendering:return
        cursor=self.text.textCursor();item=self._lines.get(cursor.blockNumber())
        if item is None:return
        row,left,prefix=item;offset=cursor.positionInBlock()-prefix
        if cursor.hasSelection():
            anchor=self.text.document().findBlock(cursor.anchor())
            if anchor.blockNumber()==cursor.blockNumber():
                other=cursor.anchor()-anchor.position()-prefix
                a,b=sorted((offset,other))
                if 0<=a<b<=min(self._block_width,len(self.data['rows'][row])-left):
                    self.row.setCurrentIndex(row);self.start.setValue(left+a+1);self.end.setValue(left+b);self.describe(row,left+a);return
        if not 0<=offset<min(self._block_width,len(self.data['rows'][row])-left):return
        col=left+offset;self.row.setCurrentIndex(row);self.start.setValue(col+1);self.end.setValue(col+1);self.describe(row,col)
    def describe(self,row,col):
        text=self.data['rows'][row];symbol=text[col];position=sum(c not in '-.' for c in text[:col+1])
        self.status.setText(f"{self.data['names'][row]} · column {col+1:,} · "+('gap (no residue)' if symbol in '-.' else f'ungapped position {position:,}: {symbol}'))
        lines=[self.status.text()]
        if 'quarantined_metadata' in self.data:
            quarantine=self.data['quarantined_metadata'];lines.extend(['UNVERIFIED OPTIONAL METADATA: '+quarantine['reason'],'Source: '+quarantine['source_name'],'Original optional fields are preserved as uninterpreted text in the native document. They are not used to assign quality scores, coordinates or annotations.'])
        quality=self.data.get('read_qualities')
        if quality is not None:
            score=quality[row][col];lines.append('Phred quality: '+(str(score) if score is not None else ('not applicable to a gap' if symbol in '-.' else 'unknown; no score invented')))
        coordinates=self.data.get('source_coordinates')
        if coordinates:
            source=coordinates['positions'][row][col];lines.append('Source position: '+(f"{source+1} / {coordinates['lengths'][row]}" if source is not None else 'gap'))
            lines.append('Coordinate basis: '+coordinates['labels'][row]);lines.append('Source orientation: '+('forward' if coordinates['directions'][row]==1 else 'reverse'))
        if 'row_descriptions' in self.data:lines.append('Description: '+self.data['row_descriptions'][row])
        if self.data.get('annotation_review'):lines.append('REVIEW: column/row edits did not recalculate structures, trees or descriptive source annotations.')
        annotation=self.data.get('stockholm')
        if annotation:
            lines.append('Stockholm annotations (PP is posterior-probability markup, not a Phred score):')
            lines.extend(f'Residue {tag}: {value[col]}' for tag,value in annotation['gr'][row].items())
            lines.extend(f'Column {tag}: {value[col]}' for tag,value in annotation['gc'].items())
            lines.extend(f'Sequence {tag}: {value}' for tag,value in annotation['gs'][row])
            lines.extend(f'File {tag}: {value}' for tag,value in annotation['gf'])
        text='\n'.join(lines);self.details.setPlainText(text[:20000]+('\nDisplay limited to 20,000 characters. All stored annotations remain in the native document.' if len(text)>20000 else ''))
    def select_range(self):
        if self.end.value()<self.start.value():self.status.setText('Last column must follow the first column.');return
        row=max(0,self.row.currentIndex());col=self.start.value()-1;self.page.setValue(col//400+1)
        for line,(r,left,prefix) in self._lines.items():
            if r==row and left<=col<left+self._block_width:
                block=self.text.document().findBlockByNumber(line);cursor=QTextCursor(block);cursor.setPosition(block.position()+prefix+col-left)
                stop=min(self.end.value(),left+self._block_width);self._rendering=True;cursor.setPosition(block.position()+prefix+stop-left,QTextCursor.KeepAnchor);self.text.setTextCursor(cursor);self.text.centerCursor();self._rendering=False
                self.describe(row,col)
                if stop<self.end.value():self.status.setText(self.status.text()+f" · selected columns {col+1}–{self.end.value()} (continues beyond this block)")
                return
    def copy_columns(self):
        a,b=self.start.value()-1,self.end.value()
        if a>=b:self.status.setText('Choose a nonempty column range.');return
        QApplication.clipboard().setText('\n'.join('>'+name+'\n'+seq[a:b] for name,seq in zip(self.data['names'],self.data['rows'])))
        self.status.setText(f'Copied columns {a+1}–{b} for all rows as aligned FASTA.')
    def edit(self,**changes):
        if self._rendering:return
        data=self.snapshot();data.update(changes)
        try:
            self.document.record=self.snapshot()
            if self.document.apply(data):self.sync()
        except ValueError as exc:
            self.sync();self.status.setText(str(exc))
    def commit_name(self):
        name=self.name.text().strip() or 'Alignment'
        if name!=self.data.get('name','Alignment'):self.edit(name=name)
    def step(self,redo):
        self.document.record=self.snapshot()
        if (self.document.redo() if redo else self.document.undo()):self.sync()
    def rename_row(self):
        index=self.row.currentIndex();name,ok=QInputDialog.getText(self,'Rename alignment row','Unique row name:',text=self.data['names'][index])
        if ok:
            try:self.document.record=self.snapshot();self.document.rename_row(index,name);self.sync()
            except ValueError as exc:self.status.setText(str(exc))
    def trim(self):
        try:self.document.record=self.snapshot();self.document.keep_columns(self.start.value()-1,self.end.value());self.sync()
        except ValueError as exc:self.status.setText(str(exc))
    def remove_gaps(self):
        try:self.document.record=self.snapshot();self.document.remove_gap_columns();self.sync()
        except ValueError as exc:self.status.setText(str(exc))
    def save(self,save_as=False):
        self.commit_name();path=None if save_as else self.document.path
        if not path:path,_=QFileDialog.getSaveFileName(self,'Save alignment document',self.data.get('name','Alignment')+'.ggealign','Native alignment (*.ggealign)')
        if not path:return False
        if not path.lower().endswith('.ggealign'):path+='.ggealign'
        try:
            data=self.snapshot();write_alignment(data,path);self.document.record=data;self.document.path=path
            from core.alignment_document import content
            self.document._saved=content(data);self.sync();self.saved.emit();return True
        except (ValueError,OSError) as exc:self.status.setText(str(exc));return False
    def export(self):
        path,_=QFileDialog.getSaveFileName(self,'Convert alignment','alignment.afa','Clustal (*.aln);;Stockholm (*.sto);;Relaxed PHYLIP (*.phy);;Nexus (*.nex);;Aligned FASTA (*.afa)')
        if path:
            try:
                from core.alignment_io import prepare_alignment_export
                from core.protein import _atomic_text
                text,losses=prepare_alignment_export(self.snapshot(),path)
                if losses and QMessageBox.question(self,'Review Alignment Export','This export requires review:\n\n'+'\n'.join('• '+item for item in losses)+'\n\nA native .ggealign save retains evidence and review flags. Export this separate copy?',QMessageBox.Yes|QMessageBox.No,QMessageBox.No)!=QMessageBox.Yes:return
                _atomic_text(path,text);self.status.setText('Exported a separate alignment copy. Native save status is unchanged.')
            except (ValueError,OSError) as exc:self.status.setText(str(exc))
    def maybe_save(self):
        if self._closed_document:return True
        self.commit_name()
        if self.document.dirty:
            answer=QMessageBox.question(self,'Unsaved alignment','Save this alignment document before closing?',QMessageBox.Save|QMessageBox.Discard|QMessageBox.Cancel,QMessageBox.Save)
            if answer==QMessageBox.Cancel or (answer==QMessageBox.Save and not self.save()):return False
        return True
    def closeEvent(self,event):
        if not getattr(self,'_close_approved',False) and not self.maybe_save():event.ignore();return
        self._closed_document=True;self.closing.emit();event.accept()
