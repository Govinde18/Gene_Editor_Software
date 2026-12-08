"""Independent protein document window with validated edits and native saving."""
from pathlib import Path
import re
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QFormLayout,QLineEdit,
    QPlainTextEdit,QLabel,QPushButton,QDialogButtonBox,QMessageBox,QFileDialog,
    QTabWidget,QTableWidget,QTableWidgetItem,QHeaderView,QAbstractItemView,QSpinBox,QWidget,QComboBox,QCheckBox)
from PySide6.QtGui import QAction,QTextCursor,QTextOption,QSyntaxHighlighter,QTextCharFormat,QColor
from PySide6.QtCore import Qt,Signal
from core.protein import ProteinRecord,ProteinDocument,normalize_protein,protein_properties,export_protein_fasta
import ui.theme as theme


class ResidueHighlighter(QSyntaxHighlighter):
    def __init__(self,document):
        super().__init__(document)
        self.enabled=True;theme.subscribe(self.rehighlight)

    def highlightBlock(self,text):
        if not self.enabled:return
        for pattern,key in (("[DE]","danger"),("[KRH]","accent"),("[STNQCY]","success"),("[BXZJUO*]","warning")):
            format=QTextCharFormat();format.setForeground(QColor(theme.c(key)))
            for match in re.finditer(pattern,text):self.setFormat(match.start(),1,format)


class ProteinEditDialog(QDialog):
    def __init__(self,record=None,parent=None):
        super().__init__(parent)
        self.original=record;self.record=None
        self.setWindowTitle("Edit Protein" if record else "New Protein");self.resize(700,560)
        layout=QVBoxLayout(self);form=QFormLayout()
        self.name=QLineEdit(record.name if record else "Protein")
        self.description=QLineEdit(record.description if record else "")
        form.addRow("Name",self.name);form.addRow("Description",self.description);layout.addLayout(form)
        self.sequence=QPlainTextEdit(record.sequence if record else "")
        self.sequence.setFont(theme.mono_font(12))
        self.sequence.setStyleSheet('QPlainTextEdit {font-family: "Consolas"; font-size: 12pt;}')
        self.sequence.setPlaceholderText("Paste single-letter amino acids. Whitespace is accepted; FASTA headers are not sequence.")
        layout.addWidget(QLabel("Amino acids (single-letter codes; * is a stop):"));layout.addWidget(self.sequence,2)
        self.notes=QPlainTextEdit(record.notes if record else "")
        layout.addWidget(QLabel("Notes:"));layout.addWidget(self.notes,1)
        self.validation=QLabel();self.validation.setWordWrap(True);layout.addWidget(self.validation)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject)
        layout.addWidget(buttons);self.ok=buttons.button(QDialogButtonBox.Ok)
        for field in (self.name,self.description):field.textChanged.connect(self._validate)
        self.sequence.textChanged.connect(self._validate);self.notes.textChanged.connect(self._validate)
        self._validate()

    def _candidate(self):
        from core.protein import normalize_protein
        unchanged=self.original and normalize_protein(self.sequence.toPlainText())==self.original.sequence
        return ProteinRecord(name=self.name.text(),description=self.description.text(),
            sequence=self.sequence.toPlainText(),notes=self.notes.toPlainText(),
            origin=self.original.origin if self.original else "",features=self.original.features if unchanged else [])

    def _validate(self):
        try:
            record=self._candidate()
            self.validation.setText(f"{len(record.sequence):,} symbols · {record.sequence.count('*')} stop symbols"+(' · Sequence changes clear feature coordinates; Undo can restore them.' if self.original and self.original.features and record.sequence!=self.original.sequence else ''))
            self.ok.setEnabled(True)
        except ValueError as error:
            self.validation.setText(str(error));self.ok.setEnabled(False)

    def accept(self):
        try:self.record=self._candidate()
        except ValueError:
            self._validate();return
        super().accept()


class ProteinWorkspace(QDialog):
    saved=Signal()
    closing=Signal()
    changed=Signal()
    def __init__(self,document,parent=None):
        super().__init__(parent)
        self._closed_document=False
        self.document=document
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.resize(1040,720);self.setMinimumSize(760,500)
        layout=QVBoxLayout(self)
        toolbar=QHBoxLayout()
        self.undo_button=None;self.redo_button=None
        for title,callback,shortcut in (("Save",self.save,"Ctrl+S"),("Save As…",self.save_as,"Ctrl+Shift+S"),
                ("Export FASTA…",self.export_fasta,None),("Evidence PDF…",self.export_pdf,None),("Edit…",self.edit,"Ctrl+E"),
                ("Undo",self.undo,"Ctrl+Z"),("Redo",self.redo,"Ctrl+Y")):
            button=QPushButton(title);button.clicked.connect(callback);toolbar.addWidget(button)
            if title=="Undo":self.undo_button=button
            if title=="Redo":self.redo_button=button
            if shortcut:
                action=QAction(self);action.setShortcut(shortcut);action.triggered.connect(callback);self.addAction(action)
        toolbar.addStretch();layout.addLayout(toolbar)
        self.summary=QLabel();self.summary.setWordWrap(True);layout.addWidget(self.summary)
        self.tabs=QTabWidget();layout.addWidget(self.tabs,1)
        page=QWidget();rowlayout=QVBoxLayout(page);controls=QHBoxLayout()
        self.find=QLineEdit();self.find.setPlaceholderText("Find exact peptide…")
        self.find.textChanged.connect(self._find_changed);self.find.returnPressed.connect(self.find_next)
        controls.addWidget(self.find,1)
        for title,direction in (("Previous",-1),("Next",1)):
            button=QPushButton(title);button.clicked.connect(lambda checked=False,direction=direction:self.navigate_find(direction));controls.addWidget(button)
        self.find_status=QLabel();controls.addWidget(self.find_status)
        controls.addWidget(QLabel("Go to residue:"));self.goto=QSpinBox();self.goto.setMinimum(1)
        self.goto.valueChanged.connect(self._goto);controls.addWidget(self.goto)
        rowlayout.addLayout(controls)
        from ui.protein_sequence_view import ProteinSequenceView
        self.sequence_view=ProteinSequenceView();self.sequence_view.setReadOnly(True)
        self.sequence_view.setFont(theme.mono_font(13));self.sequence_view.setWordWrapMode(QTextOption.WrapAnywhere)
        self.sequence_view.setStyleSheet('QPlainTextEdit {font-family: "Consolas"; font-size: 13pt;}')
        self.highlighter=ResidueHighlighter(self.sequence_view.document())
        self.colors=QCheckBox("Residue colors");self.colors.setChecked(True)
        self.colors.setToolTip("Acidic: red · basic: blue · polar: green · unresolved/stop: amber · other: text color")
        self.colors.toggled.connect(self._set_colors);controls.addWidget(self.colors)
        self.sequence_view.setToolTip("Select amino acids to copy them. Use Edit to change the sequence.")
        self.sequence_view.selectionChanged.connect(self._selection_changed)
        self.sequence_view.parts_selected.connect(self._selection_changed)
        rowlayout.addWidget(self.sequence_view);self.selection_status=QLabel();rowlayout.addWidget(self.selection_status)
        self.tabs.addTab(page,"Sequence")
        self.property_page=QWidget();prop_layout=QVBoxLayout(self.property_page)
        self.property_note=QLabel();self.property_note.setWordWrap(True);prop_layout.addWidget(self.property_note)
        self.properties=QTableWidget(0,2);self.properties.setHorizontalHeaderLabels(["Property","Value"])
        self.properties.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.properties.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        prop_layout.addWidget(self.properties);self.tabs.addTab(self.property_page,"Properties")
        self.composition=QTableWidget(0,3);self.composition.setHorizontalHeaderLabels(["Symbol","Count","Fraction of symbols (%)"])
        self.composition.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.composition.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.tabs.addTab(self.composition,"Composition")
        from ui.protein_features import ProteinFeatures
        self.feature_page=ProteinFeatures(self);self.tabs.addTab(self.feature_page,'Features / Map')
        self.notes=QPlainTextEdit();self.notes.setReadOnly(True);self.tabs.addTab(self.notes,"Notes and Origin")
        from ui.protein_alignment_panel import ProteinAlignmentPanel
        self.alignment=ProteinAlignmentPanel(self);self.tabs.addTab(self.alignment,"Alignment")
        self.alignment.region_selected.connect(self._select_alignment_region)
        self._hits=[];self._hit_index=-1
        for shortcut,direction in (("F3",1),("Shift+F3",-1)):
            action=QAction(self);action.setShortcut(shortcut)
            action.triggered.connect(lambda checked=False,direction=direction:self.navigate_find(direction));self.addAction(action)
        action=QAction(self);action.setShortcut("Ctrl+F");action.triggered.connect(self.find.setFocus);self.addAction(action)
        self.refresh()

    def refresh(self):
        record=self.document.record
        self.setWindowTitle(("• " if self.document.dirty else "")+record.name+" — Protein")
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setText(f"{record.name} · {len(record.sequence):,} symbols"+(f" · {record.description}" if record.description else ""))
        self.sequence_view.clear_segment_selection();self.sequence_view.setPlainText(record.sequence)
        self.goto.blockSignals(True);self.goto.setRange(1,len(record.sequence));self.goto.setValue(1);self.goto.blockSignals(False)
        self.undo_button.setEnabled(self.document.can_undo);self.redo_button.setEnabled(self.document.can_redo)
        values,counts,note=protein_properties(record)
        self.property_note.setText(note+" Calculated values describe sequence composition, not measured behavior.")
        self.properties.setRowCount(len(values))
        for row,(key,value) in enumerate(values.items()):
            self.properties.setItem(row,0,QTableWidgetItem(key))
            self.properties.setItem(row,1,QTableWidgetItem(f"{value:,.3f}" if isinstance(value,float) else str(value)))
        self.composition.setRowCount(len(counts))
        for row,(symbol,count) in enumerate(sorted(counts.items())):
            for column,text in enumerate((symbol,str(count),f"{100*count/len(record.sequence):.2f}")):
                self.composition.setItem(row,column,QTableWidgetItem(text))
        self.notes.setPlainText(record.notes+"\n\nOrigin:\n"+(record.origin or "No source translation recorded.")+
            "\n\nOrigin records document creation; subsequent edits can change sequence correspondence.")
        self._find_changed()
        self.feature_page.refresh()
        self.alignment.set_reference(record.sequence)
        self.changed.emit()

    def _select_alignment_region(self,start,end):
        self.tabs.setCurrentIndex(0)
        self.sequence_view.select_parts([[start,end]])

    def select_feature_parts(self,feature,show_sequence=False):
        from core.protein_locations import feature_parts
        self.sequence_view.select_parts(feature_parts(feature))
        if show_sequence:self.tabs.setCurrentIndex(0)

    def _selection_changed(self):
        cursor=self.sequence_view.textCursor();a,b=cursor.selectionStart(),cursor.selectionEnd()
        parts=self.sequence_view.selection_ranges()
        if len(parts)>1:
            locations='; '.join(f'{x+1:,}–{y:,}' for x,y in parts)
            self.selection_status.setText(f'Residues {locations} · {sum(y-x for x,y in parts):,} symbols selected across {len(parts)} segments. Copy joins selected residues only.');return
        self.selection_status.setText(f"Residues {a+1:,}–{b:,} · {b-a:,} symbols selected" if b>a else f"Position {a+1:,}")

    def _set_colors(self,enabled):
        self.highlighter.enabled=enabled;self.highlighter.rehighlight()

    def _goto(self,value):
        cursor=self.sequence_view.textCursor();cursor.setPosition(value-1)
        self.sequence_view.setTextCursor(cursor);self.sequence_view.ensureCursorVisible();self._selection_changed()

    def _find_changed(self):
        self._hits=[];self._hit_index=-1
        text=self.find.text().strip().upper()
        if not text:self.find_status.setText("");return
        try:normalize_protein(text)
        except ValueError as error:self.find_status.setText("Invalid peptide");return
        if any(ch.isspace() for ch in text):self.find_status.setText("Remove spaces from search");return
        start=0
        while (start:=self.document.record.sequence.find(text,start))>=0:
            self._hits.append(start);start+=1
        self.find_status.setText(f"{len(self._hits)} hits")

    def find_next(self):self.navigate_find(1)

    def navigate_find(self,direction):
        if not self._hits:return
        self._hit_index=((self._hit_index+direction)%len(self._hits) if self._hit_index>=0
                         else (0 if direction>0 else len(self._hits)-1))
        cursor=self.sequence_view.textCursor();cursor.setPosition(self._hits[self._hit_index])
        cursor.setPosition(self._hits[self._hit_index]+len(self.find.text().strip()),QTextCursor.KeepAnchor)
        self.sequence_view.setTextCursor(cursor);self.sequence_view.ensureCursorVisible()
        self.find_status.setText(f"{self._hit_index+1} / {len(self._hits)}")

    def edit(self):
        dialog=ProteinEditDialog(self.document.record,self)
        if dialog.exec()==QDialog.Accepted:self.document.update(dialog.record);self.refresh()
        dialog.deleteLater()

    def undo(self):self.document.undo();self.refresh()
    def redo(self):self.document.redo();self.refresh()

    def save(self):
        if not self.document.path or Path(self.document.path).suffix.lower()!=".ggp":return self.save_as()
        return self._save_to(self.document.path)

    def save_as(self):
        path,_=QFileDialog.getSaveFileName(self,"Save Protein Document",self.document.record.name+".ggp","Govinde protein (*.ggp)")
        if not path:return False
        if Path(path).suffix.lower()!=".ggp":path+=".ggp"
        return self._save_to(path)

    def _save_to(self,path):
        try:self.document.save(path)
        except OSError as error:QMessageBox.warning(self,"Save Protein",str(error));return False
        self.saved.emit();self.refresh();return True

    def export_pdf(self):
        from ui.evidence_export import EvidenceExportDialog
        r=self.document.record;dialog=EvidenceExportDialog([r.name],[r.sequence],r.name,'protein',self,features=r.features);dialog.exec();dialog.deleteLater()

    def export_fasta(self):
        path,_=QFileDialog.getSaveFileName(self,"Export Protein FASTA",self.document.record.name+".faa","Protein FASTA (*.faa *.fasta)")
        if not path:return
        try:export_protein_fasta(self.document.record,path)
        except OSError as error:QMessageBox.warning(self,"Export Protein",str(error))

    def maybe_save(self):
        if self._closed_document:return True
        if self.document.dirty:
            answer=QMessageBox.question(self,"Unsaved Protein",f"Save changes to {self.document.record.name}?",
                QMessageBox.Save|QMessageBox.Discard|QMessageBox.Cancel)
            if answer==QMessageBox.Cancel or (answer==QMessageBox.Save and not self.save()):return False
        return True

    def closeEvent(self,event):
        if getattr(self,"_close_approved",False) or self.maybe_save():
            self._closed_document=True;self.closing.emit();event.accept()
        else:event.ignore()


class TranslationDialog(QDialog):
    def __init__(self,dna,name,origin,table_id=1,parent=None):
        super().__init__(parent)
        from smart_tools.genetic_code import available_genetic_codes
        self.dna=dna;self.origin=origin;self.record=None;self.peptide=""
        self.setWindowTitle("Make Protein from DNA");self.resize(720,440)
        layout=QVBoxLayout(self);form=QFormLayout()
        self.name=QLineEdit(name+"_protein");form.addRow("Protein name",self.name)
        self.frame=QComboBox()
        for frame in (1,2,3,-1,-2,-3):self.frame.addItem(f"Frame {frame:+}",frame)
        self.code=QComboBox()
        for number,label in available_genetic_codes():self.code.addItem(f"{number}: {label}",number)
        self.code.setCurrentIndex(max(0,self.code.findData(table_id)))
        form.addRow("Reading frame",self.frame);form.addRow("Genetic code",self.code);layout.addLayout(form)
        self.preview=QPlainTextEdit();self.preview.setReadOnly(True);self.preview.setFont(theme.mono_font(12))
        layout.addWidget(self.preview,1);self.summary=QLabel();self.summary.setWordWrap(True);layout.addWidget(self.summary)
        layout.addWidget(QLabel("Stops are retained as *. Ambiguous codons become X. No automatic start-codon conversion is applied."))
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        buttons.button(QDialogButtonBox.Ok).setText("Make Protein")
        self.ok=buttons.button(QDialogButtonBox.Ok);buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject)
        layout.addWidget(buttons);self.frame.currentIndexChanged.connect(self._update);self.code.currentIndexChanged.connect(self._update)
        self._update()

    def _update(self):
        from core.protein import translate_dna
        try:
            self.peptide,remainder=translate_dna(self.dna,self.frame.currentData(),self.code.currentData())
            self.preview.setPlainText(self.peptide)
            self.summary.setText(f"{len(self.peptide):,} symbols · {self.peptide.count('*')} stops · {remainder} terminal bases omitted after frame offset")
            self.ok.setEnabled(True)
        except ValueError as error:
            self.peptide="";self.preview.clear();self.summary.setText(str(error));self.ok.setEnabled(False)

    def accept(self):
        if not self.peptide:return
        self.record=ProteinRecord(name=self.name.text(),sequence=self.peptide,
            origin=self.origin+f"\nFrame {self.frame.currentData():+}; NCBI genetic code {self.code.currentData()}.")
        super().accept()
