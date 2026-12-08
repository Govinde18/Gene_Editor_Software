"""Cloning panel: Gibson Assembly, Restriction/Insertion, TA Cloning, Golden Gate."""

from __future__ import annotations
from typing import Optional

from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QGroupBox, QPushButton,
    QLabel, QTextEdit, QLineEdit, QTabWidget, QComboBox, QSpinBox,
    QDoubleSpinBox, QTableWidget, QTableWidgetItem, QHeaderView, QScrollArea,
    QCheckBox, QRadioButton, QButtonGroup, QMessageBox, QApplication, QListWidget, QListWidgetItem, QGridLayout,
)
from PySide6.QtCore import Qt, Signal, QRectF, QPointF
from PySide6.QtGui import QPainter, QColor, QPen, QFontMetrics, QBrush

import ui.theme as theme
from core.sequence import Sequence, clean_sequence
from core.features import Feature
from core.primers import Primer as CorePrimer, reverse_complement
from cloning.gibson import GibsonAssembly
from cloning.golden_gate import GoldenGateAssembly, TYPE_IIS_ENZYMES
from restriction.digest import RestrictionDigestEngine, find_sites, Fragment
from restriction.enzyme_db import ENZYME_DB, COMMON_ENZYMES
from ui.product_viewer import ProductViewerDialog
from ui.cloning_workflow import arrange_workflow


_ENZYME_MODELS={}

def _enzyme_combo(include_none: bool = False) -> QComboBox:
    from PySide6.QtCore import QStringListModel
    cb = QComboBox()
    cb.setMinimumContentsLength(12)
    cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
    cb.setEditable(True)
    cb.setInsertPolicy(QComboBox.NoInsert)
    if include_none not in _ENZYME_MODELS:
        names = sorted(ENZYME_DB, key=lambda n: (n not in COMMON_ENZYMES, n.lower()))
        _ENZYME_MODELS[include_none]=QStringListModel((["(none)"] if include_none else [])+names,QApplication.instance())
    cb.setModel(_ENZYME_MODELS[include_none])
    return cb


def _enzyme_name(cb: QComboBox) -> Optional[str]:
    t = cb.currentText().strip()
    if not t or t == "(none)":
        return None
    lookup = {k.lower(): k for k in ENZYME_DB}
    return lookup.get(t.lower())


class _SourceCombo(QComboBox):
    def __init__(self,refresh,parent=None):super().__init__(parent);self._refresh=refresh
    def showPopup(self):self._refresh();super().showPopup()


class _SeqInput(QGroupBox):
    """Named sequence input with 'Use selection' helper."""
    source_changed=Signal()

    def __init__(self, title: str, core, seq_viewer_getter, parent=None):
        super().__init__(title, parent)
        self.core = core
        self.setAcceptDrops(True)
        self._source_sequence=None
        self._get_viewer = seq_viewer_getter
        lay = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Name:"))
        self.name = QLineEdit("Insert")
        row.addWidget(self.name, 1)
        lay.addLayout(row)
        actions = QHBoxLayout()
        b = QPushButton("Use selection")
        b.setToolTip("Copy the current selection from the sequence viewer")
        b.clicked.connect(self._use_selection)
        actions.addWidget(b)
        b2 = QPushButton("From file…")
        b2.clicked.connect(self._from_file)
        actions.addWidget(b2)
        lay.addLayout(actions)
        self.text = QTextEdit()
        self.text.setPlaceholderText("Paste sequence (FASTA header allowed)…")
        self.text.setFont(theme.mono_font(9))
        self.text.setMaximumHeight(80)
        lay.addWidget(self.text)
        region=QHBoxLayout()
        self.start=QSpinBox();self.end=QSpinBox()
        self.start.setRange(1,1);self.end.setRange(1,1)
        self.start.setKeyboardTracking(False);self.end.setKeyboardTracking(False)
        self.orientation=QComboBox();self.orientation.addItems(["Forward","Reverse complement"])
        region.addWidget(QLabel("Region:"));region.addWidget(self.start);region.addWidget(QLabel("to"));region.addWidget(self.end)
        lay.addLayout(region);lay.addWidget(self.orientation)
        self.region_note=QLabel();self.region_note.setWordWrap(True);lay.addWidget(self.region_note)
        self.text.textChanged.connect(self._region_changed)
        self.text.textChanged.connect(self._update_region_note)
        self.source_changed.connect(self._update_region_note)
        self.start.valueChanged.connect(self._update_region_note);self.end.valueChanged.connect(self._update_region_note)
        self.sources=_SourceCombo(self._fill_sources);self.sources.addItem("Choose an open document…")
        self.sources.setToolTip("Choosing copies the current DNA and annotations into this input. Choose the source again to reload later changes.")
        self.sources.activated.connect(self._choose_source);lay.insertWidget(0,self.sources)
        self._fill_sources()
        self._update_region_note()

    def _is_circular_source(self):
        return self._source_sequence is not None and self._source_sequence.is_circular and self._source_sequence.seq==self._raw_sequence()

    def _update_region_note(self,*_):
        try:circular=self._is_circular_source()
        except ValueError:circular=False
        wrap=self.start.value()>self.end.value()
        if circular:self.region_note.setText('Circular source · region crosses the origin.' if wrap else 'Circular source · set start after end to select across the origin.')
        elif wrap:self.region_note.setText('Crossing the origin requires a circular source. Reload the source or choose start before end.')
        else:self.region_note.setText('Linear or pasted DNA · select a region from start to end.')

    def _raw_sequence(self):
        raw=self.text.toPlainText().strip()
        if raw.startswith(">"):
            from core.file_io.fasta_parser import parse_fasta_text
            return parse_fasta_text(raw).seq
        return clean_sequence(raw)

    def _region_changed(self):
        try:n=len(self._raw_sequence())
        except ValueError:n=0
        if self._source_sequence and self.text.toPlainText().strip().upper()!=self._source_sequence.seq:self._source_sequence=None
        previous=[spin.blockSignals(True) for spin in (self.start,self.end)]
        for spin in (self.start,self.end):spin.setMaximum(max(1,n))
        self.start.setValue(1);self.end.setValue(max(1,n))
        for spin,blocked in zip((self.start,self.end),previous):spin.blockSignals(blocked)

    def _fill_sources(self):
        selected=self.sources.currentData();blocked=self.sources.blockSignals(True);self.sources.clear();self.sources.addItem("Choose an open document…")
        selected_index=0
        # Only documents already open in this app; no external application data.
        for window in QApplication.topLevelWidgets():
            if hasattr(window,"current_tab") and hasattr(window,"_tabs"):
                for i in range(window._tabs.count()):
                    core=getattr(window._tabs.widget(i),'core',None);seq=getattr(core,'sequence',None)
                    if isinstance(seq,Sequence):
                        self.sources.addItem(f'{seq.name} · {len(seq):,} bp',seq)
                        self.sources.setItemData(self.sources.count()-1,getattr(core,'file_path',None) or 'Unsaved DNA document',Qt.ToolTipRole)
                        if seq is selected:selected_index=self.sources.count()-1
                if hasattr(self,'gibson_pcr') and callable(getattr(window,'_recent',None)):
                    from pathlib import Path
                    for path in window._recent():
                        self.sources.addItem('Recent: '+Path(path).name,path)
                        self.sources.setItemData(self.sources.count()-1,path,Qt.ToolTipRole)
        self.sources.setCurrentIndex(selected_index);self.sources.blockSignals(blocked)

    def _choose_source(self,index):
        sequence=self.sources.itemData(index)
        if isinstance(sequence,str):self._load_path(sequence);return
        if sequence is not None:
            self.name.setText(sequence.name);self.text.setPlainText(sequence.seq);self._source_sequence=sequence.clone();self.source_changed.emit()

    def dragEnterEvent(self,event):
        if event.mimeData().hasUrls() and len(event.mimeData().urls())==1:event.acceptProposedAction()

    def dropEvent(self,event):
        path=event.mimeData().urls()[0].toLocalFile()
        if path:self._load_path(path);event.acceptProposedAction()

    def sequence(self) -> str:
        if self._source_sequence is not None and self._source_sequence.file_metadata.get('strandedness')=='single':raise ValueError('This operation requires double-stranded DNA. Use NEBuilder’s single-stranded oligo workflow for a single-stranded insert.')
        seq=self._raw_sequence()
        if not seq:return ""
        from core.cloning_regions import region_dna
        return region_dna(seq,self.start.value(),self.end.value(),self._is_circular_source(),bool(self.orientation.currentIndex()))

    def _use_selection(self):
        v = self._get_viewer()
        if v:
            from core.cloning_regions import selection_arc
            source=v.canvas().sequence
            if source is None:return
            arc=selection_arc(v.get_selected_ranges(),len(source),source.is_circular)
            if arc is None:
                self.region_note.setText('Select one contiguous DNA region, including a single arc across a circular origin. Separate joined regions cannot define one fragment.');return
            self.name.setText(source.name);self.text.setPlainText(source.seq);self._source_sequence=source.clone()
            self.start.setValue(arc[0]+1);self.end.setValue(arc[1]);self.orientation.setCurrentIndex(0);self.source_changed.emit()

    def _from_file(self):
        from PySide6.QtWidgets import QFileDialog
        from core.engine import CoreEngine
        path, _ = QFileDialog.getOpenFileName(self, "Open insert", "", "Sequence files (*.gge *.dna *.gb *.gbk *.fasta *.fa *.fna)")
        if path:
            self._load_path(path)

    def _load_path(self,path):
        from core.cloning_annotations import load_cloning_source
        try:
            s=load_cloning_source(path);self.text.setPlainText(s.seq);self.name.setText(s.name);self._source_sequence=s;self.source_changed.emit()
        except (OSError,ValueError) as exc:QMessageBox.warning(self,"Cannot load fragment",str(exc))


class InsertCollection(QWidget):
    """Ordered source templates with an editor for the selected fragment."""
    structure_changed=Signal()
    selection_changed=Signal()

    def __init__(self,editor):
        super().__init__();self.editor=editor;self._loading=False
        layout=QVBoxLayout(self);layout.setContentsMargins(0,0,0,0)
        self.list=QListWidget();self.list.setMaximumHeight(120);layout.addWidget(self.list)
        row=QHBoxLayout()
        for label,slot in [("Add",self.add),("Remove",self.remove),("Move Up",lambda:self.move(-1)),("Move Down",lambda:self.move(1))]:
            button=QPushButton(label);button.clicked.connect(slot);row.addWidget(button)
        layout.addLayout(row);layout.addWidget(editor)
        self.list.currentRowChanged.connect(self._load)
        editor.text.textChanged.connect(self._store);editor.name.textChanged.connect(self._store)
        editor.start.valueChanged.connect(self._store);editor.end.valueChanged.connect(self._store)
        editor.orientation.currentIndexChanged.connect(self._store)
        editor.source_changed.connect(self._source_imported)
        self.add()

    def _source_imported(self):
        self._store();self.structure_changed.emit()

    def _store(self,*_):
        if self._loading:return
        item=self.list.currentItem()
        if item:
            data=dict(item.data(Qt.UserRole) or {})
            data.update(name=self.editor.name.text(),raw=self.editor.text.toPlainText(),
                start=self.editor.start.value(),end=self.editor.end.value(),orientation=self.editor.orientation.currentIndex(),source=self.editor._source_sequence)
            if hasattr(self.editor,'gibson_pcr'):
                data.update(gibson_pcr=self.editor.gibson_pcr.isChecked(),forward_name=self.editor.gibson_forward.text(),reverse_name=self.editor.gibson_reverse.text())
                if data.get('gibson_manual_primers'):
                    data['gibson_manual_primers']=dict(data['gibson_manual_primers'],names=[self.editor.gibson_forward.text(),self.editor.gibson_reverse.text()])
                if hasattr(self.editor,'homology_prefix'):data.update(added_prefix=self.editor.homology_prefix.text(),added_suffix=self.editor.homology_suffix.text())
                if hasattr(self.editor,'homology_strandedness'):data['strandedness']=self.editor.homology_strandedness.currentData()
            item.setData(Qt.UserRole,data)
            item.setText(f'{self.list.currentRow()+1}. {self.editor.name.text() or "Insert"} {"←" if self.editor.orientation.currentIndex() else "→"}')

    def _load(self,row):
        item=self.list.item(row)
        if not item:return
        self._loading=True
        controls=self.editor.findChildren(QWidget)
        blocked=[control.blockSignals(True) for control in controls]
        data=item.data(Qt.UserRole)
        self.editor.name.setText(data["name"]);self.editor.text.setPlainText(data["raw"])
        self.editor._region_changed()
        self.editor.start.setValue(data["start"]);self.editor.end.setValue(data["end"])
        self.editor.orientation.setCurrentIndex(data["orientation"])
        self.editor._source_sequence=data.get("source")
        if hasattr(self.editor,'gibson_pcr'):
            self.editor.gibson_pcr.setChecked(data.get('gibson_pcr',True))
            if hasattr(self.editor,'homology_prefix'):self.editor.homology_prefix.setText(data.get('added_prefix',''));self.editor.homology_suffix.setText(data.get('added_suffix',''))
            if hasattr(self.editor,'homology_strandedness'):self.editor.homology_strandedness.setCurrentIndex(1 if data.get('strandedness')=='single' else 0)
            self.editor.gibson_forward.setText(data.get('forward_name',''));self.editor.gibson_reverse.setText(data.get('reverse_name',''))
        self.editor._update_region_note()
        for control,previous in zip(controls,blocked):control.blockSignals(previous)
        self._loading=False
        self.selection_changed.emit()

    def add(self):
        if self.list.count()>=10:return
        self._store()
        item=QListWidgetItem(f"Insert {self.list.count()+1}")
        item.setData(Qt.UserRole,dict(name=f"Insert {self.list.count()+1}",raw="",start=1,end=1,orientation=0))
        self.list.addItem(item);self.list.setCurrentItem(item)
        self.structure_changed.emit()

    def remove(self):
        if self.list.count()>1:self.list.takeItem(self.list.currentRow());self.structure_changed.emit()

    def move(self,direction):
        row=self.list.currentRow();target=row+direction
        if not 0<=target<self.list.count():return
        self._store();self._loading=True
        item=self.list.takeItem(row);self.list.insertItem(target,item)
        self._loading=False;self.list.setCurrentRow(target)
        self.structure_changed.emit()

    def fragments(self):
        self._store();parts=[]
        for i in range(self.list.count()):
            data=self.list.item(i).data(Qt.UserRole)
            raw=data["raw"].strip()
            if raw.startswith(">"):
                from core.file_io.fasta_parser import parse_fasta_text
                seq=parse_fasta_text(raw).seq
            else:seq=clean_sequence(raw)
            if not seq:raise ValueError(f"Insert {i+1} is empty. Add DNA or remove the fragment.")
            from core.cloning_regions import region_dna
            source=data.get('source');circular=source is not None and source.is_circular and source.seq==seq
            try:seq=region_dna(seq,data['start'],data['end'],circular,bool(data['orientation']))
            except ValueError as exc:raise ValueError(f'Insert {i+1}: {exc}') from exc
            parts.append((data["name"],seq))
        return parts

    def annotations(self):
        """Selected donor annotations in oriented insert coordinates."""
        return [(prepared.features,-1 if self.list.item(index).data(Qt.UserRole)['orientation'] else 1)
                for index,(prepared,counts,issues) in enumerate(self.prepared_sources())]

    def prepared_sources(self):
        """Crop/orient copied annotation records against the exact selected DNA."""
        from core.cloning_annotations import transfer_segments
        result=[]
        for index,(name,dna) in enumerate(self.fragments()):
            data=self.list.item(index).data(Qt.UserRole);source=data.get('source');prepared=Sequence(name=name,seq=dna,topology='linear')
            counts=dict(features=0,primers=0,omitted=0,translation_review=0);issues=[]
            if source is not None:
                from core.cloning_regions import region_mapping
                counts=transfer_segments(source,prepared,region_mapping(len(source),data['start'],data['end'],source.is_circular,bool(data['orientation'])),issues=issues)
            result.append((prepared,counts,issues))
        return result


# =====================================================================
class GibsonTab(QWidget):
    method_name="Gibson Assembly"
    product_ready = Signal(object, str)     # Sequence, report

    def __init__(self, core, seq_viewer_getter, parent=None):
        super().__init__(parent)
        self.core = core
        self._get_viewer = seq_viewer_getter
        scroll = QScrollArea(); scroll.setWidgetResizable(True); scroll.setFrameShape(QScrollArea.NoFrame)
        inner = QWidget(); layout = QVBoxLayout(inner)

        vec = QGroupBox("Vector (this file)")
        vl = QFormLayout(vec)
        self._vec_info = QLabel("No file loaded");self._vec_info.setWordWrap(True)
        vl.addRow(self._vec_info)
        self._lin_mode = QComboBox()
        self._lin_mode.addItems(["Linearise at position", "Linearise between two enzyme sites", "Linearise with one enzyme", "Replace selected region", "Use current linear vector (full length)"])
        self._lin_mode.currentIndexChanged.connect(self._mode_changed)
        vl.addRow("Open vector:", self._lin_mode)
        self._lin_pos = QSpinBox(); self._lin_pos.setRange(1, 10_000_000)
        vl.addRow("Position:", self._lin_pos)
        self._enz1 = _enzyme_combo(); self._enz2 = _enzyme_combo(include_none=True)
        self._enz1.setCurrentText("EcoRI")
        vl.addRow("Enzyme 1:", self._enz1)
        vl.addRow("Enzyme 2:", self._enz2)
        self._replace_start=QSpinBox();self._replace_end=QSpinBox()
        for spin in (self._replace_start,self._replace_end):spin.setRange(1,10_000_000);spin.setKeyboardTracking(False)
        rr=QHBoxLayout();rr.addWidget(self._replace_start);rr.addWidget(QLabel("to"));rr.addWidget(self._replace_end)
        selected=QPushButton("Use current selection");selected.clicked.connect(self.use_selection)
        vl.addRow("Replace bases:",rr);vl.addRow(selected)
        layout.addWidget(vec)

        self._insert = _SeqInput("Donor / insert", core, seq_viewer_getter)
        self._inserts=InsertCollection(self._insert)
        layout.addWidget(self._inserts)

        params = QGroupBox("Assembly parameters")
        form = QFormLayout(params)
        self._overlap = QSpinBox(); self._overlap.setRange(15, 60); self._overlap.setValue(20); self._overlap.setSuffix(" bp")
        form.addRow("Homology tail per primer:", self._overlap)
        self._design_mode = QComboBox()
        self._design_mode.addItems(["Exact junction overlaps", "Legacy tails on both insert primers"])
        form.addRow("Design convention:", self._design_mode)
        self._preparation = QComboBox(); self._preparation.addItems(["Opened vector", "PCR amplify vector"])
        form.addRow("Vector preparation:", self._preparation)
        self._allocation = QComboBox(); self._allocation.addItems(["Downstream tails", "Split across primers"])
        form.addRow("Allocate homology:", self._allocation)
        self._junction_lengths = QLineEdit(); self._junction_lengths.setPlaceholderText("Optional: 20, 25, 20 (one length per junction)")
        form.addRow("Individual overlaps:", self._junction_lengths)
        form.labelForField(self._overlap).setText("Default overlap length:")
        self._tm = QDoubleSpinBox(); self._tm.setRange(45, 75); self._tm.setValue(60); self._tm.setSuffix(" °C")
        form.addRow("Annealing Tm target:", self._tm)
        self._min_anneal = QSpinBox(); self._min_anneal.setRange(15, 35); self._min_anneal.setValue(18)
        self._max_anneal = QSpinBox(); self._max_anneal.setRange(18, 45); self._max_anneal.setValue(30)
        ar = QHBoxLayout(); ar.addWidget(self._min_anneal); ar.addWidget(QLabel("–")); ar.addWidget(self._max_anneal); ar.addStretch()
        form.addRow("Annealing length:", ar)
        layout.addWidget(params)

        btn = QPushButton("Design primers and assemble")
        btn.setProperty("primary", "true")
        btn.clicked.connect(self._simulate)
        layout.addWidget(btn)

        self._primers = QTableWidget(0, 5)
        self._primers.setHorizontalHeaderLabels(["Primer", "Sequence (5'→3')", "nt", "Tm anneal", "Tm full"])
        self._primers.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        for column,width in ((0,100),(2,35),(3,65),(4,75)):self._primers.setColumnWidth(column,width)
        self._primers.setColumnHidden(4,True)
        self._primers.horizontalHeaderItem(1).setToolTip('Complete ordered oligo; orange added tail and the remaining template-binding segment. Open Primer Details to copy the full sequence.')
        self._primers.horizontalHeaderItem(3).setToolTip('Annealing-segment Tm estimate. Full-oligo Tm is available in Primer Details.')
        self._primers.setEditTriggers(QTableWidget.DoubleClicked|QTableWidget.EditKeyPressed)
        self._primers.itemChanged.connect(self._rename_primer)
        from ui.primer_sequence_delegate import PrimerSequenceDelegate
        self._primers.setItemDelegateForColumn(1,PrimerSequenceDelegate(self._primers))
        self._primers.setSelectionBehavior(QTableWidget.SelectRows);self._primers.setSelectionMode(QTableWidget.SingleSelection)
        self._primers.cellDoubleClicked.connect(lambda row,col:self._inspect_designed(row) if col else None)
        self._primers.setMinimumHeight(140)
        layout.addWidget(self._primers)
        prow = QHBoxLayout()
        b_add = QPushButton("Add primers to My Primers")
        b_add.clicked.connect(self._add_primers)
        self._primer_add=b_add;b_add.setEnabled(False)
        self._primer_export=QPushButton("Export Primers…");self._primer_export.setEnabled(False)
        self._primer_export.clicked.connect(self._export_primers)
        b_show = QPushButton("Show product")
        b_show.clicked.connect(self._show_product)
        prow.addWidget(b_add);prow.addWidget(self._primer_export); prow.addWidget(b_show); prow.addStretch()
        self._primer_details=QPushButton('Primer Details…');self._primer_details.setEnabled(False);self._primer_details.clicked.connect(lambda:self._inspect_designed());prow.insertWidget(0,self._primer_details)
        layout.addLayout(prow)

        self._result = QTextEdit(); self._result.setReadOnly(True); self._result.setFont(theme.mono_font(9))
        self._result.setMinimumHeight(140)
        layout.addWidget(self._result)
        layout.addStretch()
        scroll.setWidget(inner)
        outer = QVBoxLayout(self); outer.setContentsMargins(0, 0, 0, 0); outer.addWidget(scroll)
        self._last = None
        b_show.hide()
        self._choose_primers_button=QPushButton('Choose Overlapping PCR Primers…');self._choose_primers_button.clicked.connect(self._choose_primers)
        arrange_workflow(self,layout,[vec],[self._inserts],[self._choose_primers_button,params,self._primers,prow,self._result],btn)
        self._inserts.structure_changed.connect(self._workflow.invalidate)
        self._inserts.selection_changed.connect(self._workflow.refresh_sources)
        self._mode_changed()
        self._homology_vector_box=vec;self._homology_parameters=params
        if type(self) is GibsonTab:self._install_homology_workspace()

    def _install_homology_workspace(self):
        from ui.gibson_workspace import GibsonWorkspace
        self.gibson=GibsonWorkspace(self,self._homology_vector_box,self._homology_parameters)

    def _mode_changed(self):
        m = self._lin_mode.currentIndex()
        self._lin_pos.setEnabled(m == 0)
        self._enz1.setEnabled(m in (1, 2))
        self._enz2.setEnabled(m == 1)
        self._replace_start.setEnabled(m==3);self._replace_end.setEnabled(m==3)

    def use_selection(self):
        viewer=self._get_viewer()
        if viewer:
            region=viewer.get_selected_range()
            if region and region[1]>region[0]:
                self._lin_mode.setCurrentIndex(3)
                self._replace_start.setValue(region[0]+1);self._replace_end.setValue(region[1])
            else:
                self._lin_mode.setCurrentIndex(0);self._lin_pos.setValue(viewer.caret()+1)

    def refresh(self):
        s=self.gibson.source() if hasattr(self,'gibson') else self.core.sequence
        if s:
            self._vec_info.setText(f"{s.name}  •  {len(s):,} bp  •  {s.topology}  •  {len(s.features)} features")
            self._lin_pos.setMaximum(max(1, len(s)))
            for spin in (self._replace_start,self._replace_end):spin.setMaximum(max(1,len(s)))
        else:
            self._vec_info.setText("No file loaded")

    def _vector_parts(self):
        """Return (backbone_seq, insertion_pos, removed_range) after opening the vector."""
        s = self.core.sequence
        seq = s.seq
        m = self._lin_mode.currentIndex()
        if m == 4:
            if s.is_circular:raise ValueError("This preparation requires a linear vector document")
            return seq, len(s), (len(s), len(s))
        if m==3:
            a,b=self._replace_start.value()-1,self._replace_end.value()
            if a>=b:raise ValueError("Choose a nonempty replacement region")
            return seq[b:]+seq[:a],a,(a,b)
        if m == 0:
            pos = self._lin_pos.value() - 1
            return seq[pos:] + seq[:pos], pos, (pos, pos)
        e1 = _enzyme_name(self._enz1)
        if not e1:
            raise ValueError("Choose enzyme 1")
        s1 = find_sites(seq, e1, s.is_circular,s.chemistry)
        if len(s1) != 1:
            raise ValueError(f"{e1} cuts {len(s1)} times (need exactly 1)")
        if m == 2:
            pos = s1[0].cut_top
            return seq[pos:] + seq[:pos], pos, (pos, pos)
        e2 = _enzyme_name(self._enz2)
        if not e2:
            raise ValueError("Choose enzyme 2")
        s2 = find_sites(seq, e2, s.is_circular,s.chemistry)
        if len(s2) != 1:
            raise ValueError(f"{e2} cuts {len(s2)} times (need exactly 1)")
        a, b = sorted((s1[0].cut_top, s2[0].cut_top))
        # remove stuffer between a and b
        return seq[b:] + seq[:a], a, (a, b)

    def _simulate(self):
        if hasattr(self,'gibson'):
            self.gibson.simulate();return
        from cloning.gibson_plan import plan_gibson
        self._simulate_plan(plan_gibson, "Gibson")

    def _inspect_designed(self,row=None):
        from ui.cloning_primer_dialog import inspect_designed_primer
        inspect_designed_primer(self,row)

    def _choose_primers(self):
        from ui.homology_options_dialog import HomologyOptionsDialog
        from PySide6.QtWidgets import QDialog
        before=self._workflow._source_state();dialog=HomologyOptionsDialog(self,self)
        try:
            if dialog.exec()!=QDialog.Accepted:return
            if before!=self._workflow._source_state():
                self._workflow.invalidate();self._result.setPlainText('Sources changed while choosing primers. Review inputs and choose primers again.');return
            data=dialog.values();previous={key:getattr(self,key).blockSignals(True) for key in data}
            try:
                for key,value in data.items():
                    control=getattr(self,key)
                    if isinstance(control,QComboBox):control.setCurrentIndex(value)
                    elif isinstance(control,(QSpinBox,QDoubleSpinBox)):control.setValue(value)
                    else:control.setText(value)
            finally:
                for key,blocked in previous.items():getattr(self,key).blockSignals(blocked)
            self._workflow.invalidate();self._workflow.preview()
        finally:dialog.deleteLater()

    def _simulate_plan(self, planner, method_name):
        self._last=None
        self._designed=[]
        self._planned_primers=[];self._primer_contexts=[]
        self._primers.setRowCount(0)
        try:
            if not self.core.sequence:raise ValueError("Open a circular vector first.")
            backbone,position,removed=self._vector_parts()
            extra = {}
            if self._design_mode.currentIndex() == 0:
                from cloning.homology import plan_homology
                planner = plan_homology
                raw = self._junction_lengths.text().strip()
                try:lengths = [int(s.strip()) for s in raw.split(",")] if raw else None
                except ValueError:raise ValueError("Enter comma-separated whole-number junction lengths")
                extra = dict(method=method_name, preparation=self._preparation.currentText(),
                             allocation=self._allocation.currentText(), junction_lengths=lengths)
            plan=planner(self.core.sequence,self._inserts.fragments(),removed[0],removed[1],
                overlap=self._overlap.value(),target_tm=self._tm.value(),
                min_anneal=self._min_anneal.value(),max_anneal=self._max_anneal.value(), **extra)
            if self._lin_mode.currentIndex() in (1, 2):
                plan.warnings.append("Enzyme opening uses top-strand cut coordinates; staggered-end polishing/resection is not modeled. Review the fusion boundaries.")
            offset=removed[0]
            from core.cloning_annotations import transfer_segments
            donor_counts=dict(features=0,primers=0,omitted=0,translation_review=0)
            for index,(prepared,counts,issues) in enumerate(self._inserts.prepared_sources()):
                name,seq=prepared.name,prepared.seq
                strand=-1 if self._inserts.list.item(index).data(Qt.UserRole)['orientation'] else 1
                for feature in plan.product.features:
                    if feature.start==offset and feature.name==name:feature.strand=strand
                product_issues=[]
                copied=transfer_segments(prepared,plan.product,[(0,len(prepared),offset,1)],issues=product_issues)
                for key in donor_counts:donor_counts[key]+=copied[key]
                donor_counts['omitted']+=counts['omitted']
                plan.warnings.extend(f'Donor {index+1} ({name}): {issue}' for issue in issues if not issue.startswith('Annotation '))
                plan.warnings.extend(f'Donor {index+1} preparation ({name}): {issue}' for issue in issues if issue.startswith('Annotation ') and 'Verified cloning coordinate transfer.' in issue)
                plan.warnings.extend(f'Donor {index+1} ({name}): {issue}' for issue in product_issues)
                offset+=len(seq)
            plan.annotation_counts['donor']=donor_counts
            self._plan=plan
            from core.designed_primer_review import paired_template_contexts
            templates=([(self.core.sequence.name,backbone)] if getattr(plan,'preparation','')=='PCR amplify vector' else [])+self._inserts.fragments()
            self._primer_contexts=paired_template_contexts(plan.primers,templates);self._planned_primers=list(plan.primers)
            for primer in plan.primers:
                row=self._primers.rowCount();self._primers.insertRow(row)
                values=[primer.name,primer.sequence,str(primer.length),f"{primer.tm_annealing:.1f}",f"{primer.tm_full:.1f}"]
                for column,value in enumerate(values):
                    item=QTableWidgetItem(value);item.setToolTip(value)
                    if column==1:
                        item.setData(Qt.UserRole,{'tail_length':len(primer.overlap_region)})
                        item.setToolTip(f'5′ tail ({len(primer.overlap_region)} nt): {primer.overlap_region or "None"}\nTemplate-binding segment ({len(primer.annealing_region)} nt): {primer.annealing_region}\nDouble-click for prepared-template binding details.')
                    if column:item.setFlags(item.flags()&~Qt.ItemIsEditable)
                    self._primers.setItem(row,column,item)
                context=self._primer_contexts[row]
                self._designed.append(CorePrimer(name=primer.name,sequence=primer.sequence,description=f"{method_name} PCR primer for prepared/oriented template {context[0]}; {len(primer.overlap_region)} nt added 5′ tail and {len(primer.annealing_region)} nt template-binding segment."))
            self._junction_data=[(a,b,f"{len(seq)} bp: {seq}") for a,b,seq in plan.junctions]
            report=plan.report()
            plan.product.comments=report
            self._last=(plan.product,report);self._result.setPlainText(report)
            self._primer_add.setEnabled(True)
            self._primer_export.setEnabled(True)
            self._primer_details.setEnabled(bool(plan.primers))
            self._show_product()
        except ValueError as exc:
            self._primer_add.setEnabled(False)
            self._primer_export.setEnabled(False)
            self._primer_details.setEnabled(False)
            self._result.setPlainText(str(exc))

    def _rename_primer(self,item):
        row=item.row()
        if item.column()!=0 or not getattr(self,"_last",None) or row>=len(getattr(self,"_designed",[])):return
        name=item.text().strip()
        if not name:
            blocked=self._primers.blockSignals(True)
            try:item.setText(self._plan.primers[row].name)
            finally:self._primers.blockSignals(blocked)
            return
        self._designed[row].name=name;self._plan.primers[row].name=name
        if hasattr(self._plan,'product_primers') and row<len(self._plan.product_primers):self._plan.product_primers[row].name=name
        product,old_report=self._last;report=self._plan.report()
        comments=product.comments;product.comments=report+(comments[len(old_report):] if comments.startswith(old_report) else '')
        self._last=(product,report);self._result.setPlainText(report)
        if hasattr(self,"_workflow"):
            previous=self._workflow._report;self._workflow._report=report+(previous[len(old_report):] if previous.startswith(old_report) else '')

    def _export_primers(self):
        if not getattr(self,"_designed",None):return
        from PySide6.QtWidgets import QFileDialog
        method_name = getattr(self, "method_name", "In-Fusion" if isinstance(self, InFusionTab) else "Gibson")
        path,_=QFileDialog.getSaveFileName(self,f"Export {method_name} primers",f"{method_name.replace('-', '_')}_primers.fasta","FASTA (*.fasta)")
        if path:
            try:
                with open(path,"w",encoding="utf-8") as stream:
                    for primer in self._designed:stream.write(f">{primer.name.replace(chr(10),' ').replace(chr(13),' ')}\n{primer.sequence}\n")
            except OSError as exc:QMessageBox.warning(self,"Cannot export primers",str(exc))

    def _add_primers(self):
        if not getattr(self, "_designed", None) or not self.core.sequence or not self._workflow._current_preview():
            return
        primers=[CorePrimer(name=p.name,sequence=p.sequence,description=p.description) for p in self._designed]
        count=self.core.add_primers(primers)
        QMessageBox.information(self, "Primers", f"Added {count} primers to this document. Undo removes the batch in one step. Binding sites are located on this document; prepared-template coordinates remain in the design review.")

    def _show_product(self):
        if self._last:
            self.product_ready.emit(*self._last)


class InFusionTab(GibsonTab):
    method_name="In-Fusion"
    """In-Fusion interface using an explicitly labeled exact-homology model."""

    def __init__(self, core, seq_viewer_getter, parent=None):
        super().__init__(core, seq_viewer_getter, parent)
        self._overlap.setValue(15)
        params = self._overlap.parentWidget()
        if params and params.layout():
            params.setTitle("In-Fusion primer design")
            label = params.layout().labelForField(self._overlap)
            if label:
                label.setText("Default overlap length:")
        self._primers.setHorizontalHeaderLabels(["Primer", "Sequence (5′→3′)", "nt", "Anneal Tm", "Full-length Tm"])
        for button in self.findChildren(QPushButton):
            if button.text() == "Design primers and assemble":
                button.setText("Design In-Fusion primers and preview")
        self._install_homology_workspace()

    def _simulate(self):
        if hasattr(self,"gibson"):return self.gibson.simulate()
        from cloning.in_fusion import plan_in_fusion
        self._simulate_plan(plan_in_fusion, "In-Fusion")


class NEBuilderTab(GibsonTab):
    method_name = "NEBuilder HiFi"

    def __init__(self, core, seq_viewer_getter, parent=None):
        super().__init__(core, seq_viewer_getter, parent)
        self._design_mode.setCurrentIndex(0)
        self._design_mode.setEnabled(False)
        self._overlap.parentWidget().setTitle("NEBuilder HiFi junction and primer design")
        self._install_homology_workspace()

    def _simulate(self):
        if hasattr(self,"gibson"):return self.gibson.simulate()
        from cloning.homology import plan_homology
        self._simulate_plan(plan_homology, self.method_name)


# =====================================================================
class RestrictionTab(QWidget):
    product_ready = Signal(object, str)

    def __init__(self, core, seq_viewer_getter, parent=None):
        super().__init__(parent)
        self.core = core
        self.engine = RestrictionDigestEngine(core)
        scroll = QScrollArea(); scroll.setWidgetResizable(True); scroll.setFrameShape(QScrollArea.NoFrame)
        inner = QWidget(); layout = QVBoxLayout(inner)

        vec = QGroupBox("Vector (this file) — cut with")
        vl = QFormLayout(vec)
        self._vec_info = QLabel("No file loaded");self._vec_info.setWordWrap(True)
        vl.addRow(self._vec_info)
        self._v1 = _enzyme_combo(); self._v2 = _enzyme_combo(include_none=True)
        self._v1.setCurrentText("EcoRI"); self._v2.setCurrentText("BamHI")
        vl.addRow("Enzyme 1 (5' side):", self._v1)
        vl.addRow("Enzyme 2 (3' side):", self._v2)
        layout.addWidget(vec)

        self._insert = _SeqInput("Insert — cut with", core, seq_viewer_getter)
        il = self._insert.layout()
        row = QHBoxLayout()
        self._same = QCheckBox("Same enzymes as vector"); self._same.setChecked(True)
        self._same.toggled.connect(self._same_toggled)
        row.addWidget(self._same)
        self._i1 = _enzyme_combo(); self._i2 = _enzyme_combo(include_none=True)
        row.addWidget(QLabel("1:")); row.addWidget(self._i1); row.addWidget(QLabel("2:")); row.addWidget(self._i2)
        il.addLayout(row)
        layout.addWidget(self._insert)

        b = QPushButton("Check ends & ligate")
        b.setProperty("primary", "true")
        b.clicked.connect(self._simulate)
        layout.addWidget(b)

        self._ends = QTableWidget(0, 4)
        self._ends.setHorizontalHeaderLabels(["Junction", "Vector end", "Insert end", "Compatible"])
        self._ends.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self._ends.setEditTriggers(QTableWidget.NoEditTriggers)
        self._ends.setMaximumHeight(110)
        layout.addWidget(self._ends)

        self._result = QTextEdit(); self._result.setReadOnly(True); self._result.setFont(theme.mono_font(9))
        layout.addWidget(self._result, 1)
        scroll.setWidget(inner)
        outer = QVBoxLayout(self); outer.setContentsMargins(0, 0, 0, 0); outer.addWidget(scroll)
        self._same_toggled(True)
        self._last = None
        choices = QGroupBox("Choose digest fragments and orientation")
        cf = QFormLayout(choices)
        self._pairs = QComboBox(); self._pairs.addItem("List compatible fragments first")
        self._pairs.setMinimumContentsLength(28);self._pairs.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self._list_pairs = QPushButton("List compatible fragments")
        self._list_pairs.clicked.connect(self._refresh_pairs)
        cf.addRow(self._list_pairs);cf.addRow("Ligation product:",self._pairs)
        self._dephosphorylate_vector=QCheckBox("Dephosphorylate vector after digestion")
        self._dephosphorylate_insert=QCheckBox("Dephosphorylate insert after digestion")
        cf.addRow(self._dephosphorylate_vector);cf.addRow(self._dephosphorylate_insert)
        self._pair_key = None
        arrange_workflow(self,layout,[vec],[self._insert],[choices,self._ends,self._result],b)

    def _same_toggled(self, on):
        self._i1.setEnabled(not on); self._i2.setEnabled(not on)

    def refresh(self):
        if self.core.sequence:
            s = self.core.sequence
            self._vec_info.setText(f"{s.name}  •  {len(s):,} bp  •  {s.topology}")

    @staticmethod
    def _end_desc(enz: str, ov: str, kind: str) -> str:
        if kind == "blunt":
            return f"{enz} (blunt)"
        return f"{enz} ({kind} {ov or '?'})"

    @staticmethod
    def _compatible(v_ov: str, v_kind: str, i_ov: str, i_kind: str) -> bool:
        if v_kind == "blunt" and i_kind == "blunt":
            return True
        return v_kind == i_kind and v_ov.upper() == i_ov.upper() and bool(v_ov)

    def _cut_two(self, seq: str, circular: bool, e1: str, e2: Optional[str], label: str):
        """Return (fragments, sites) after cutting with e1 (+e2)."""
        enz = [e1] + ([e2] if e2 and e2 != e1 else [])
        res = self.engine.digest(enz, seq=seq, circular=circular)
        for e in enz:
            c = sum(1 for s in res.cut_sites if s.enzyme == e)
            if c == 0:
                raise ValueError(f"{e} does not cut the {label}")
        return res

    def _inputs(self):
        if not self.core.sequence:
            raise ValueError("Open a vector first")
        if self.core.sequence.file_metadata.get('strandedness')=='single':raise ValueError('Restriction cloning requires a double-stranded vector.')
        ins = self._insert.sequence()
        v1, v2 = _enzyme_name(self._v1), _enzyme_name(self._v2)
        i1, i2 = (v1, v2) if self._same.isChecked() else (_enzyme_name(self._i1), _enzyme_name(self._i2))
        if not v1 or not i1:
            raise ValueError("Choose vector and insert enzymes")
        return (self.core.seq_str, self.core.sequence.is_circular, ins, v1, v2, i1, i2,
                repr(self.core.sequence.chemistry),repr(getattr(self._insert._source_sequence,"chemistry",{})))

    def _refresh_pairs(self):
        from cloning.restriction_plan import digest_choices, compatible_pairs
        self._pair_key = None
        self._pairs.blockSignals(True)
        self._pairs.clear();self._pairs.addItem("Choose fragments and orientation…", None)
        try:
            key = self._inputs()
            seq, circular, ins, v1, v2, i1, i2 = key[:7]
            self._backbones = digest_choices(seq, circular, list(dict.fromkeys(e for e in (v1,v2) if e)),self.core.sequence.chemistry)
            self._insert_fragments = digest_choices(ins, False, list(dict.fromkeys(e for e in (i1,i2) if e)),getattr(self._insert._source_sequence,"chemistry",{}))
            pairs = compatible_pairs(self._backbones, self._insert_fragments)
            for a,b,orientation in pairs:
                v,i = self._backbones[a],self._insert_fragments[b]
                label = f"Backbone {a+1}: {v.size} bp [{v.start}→{v.end}] + insert {b+1}: {i.size} bp [{i.start}→{i.end}] · {orientation}"
                self._pairs.addItem(label,(a,b,orientation))
            self._pair_key = key
            self._result.setPlainText(f"{len(pairs)} compatible choices. Select a product, then Preview Product. Boundaries are zero-based top-strand cut positions. Natural unprepared ends are excluded.")
        except ValueError as exc:self._result.setPlainText(str(exc))
        finally:self._pairs.blockSignals(False)
        message=self._result.toPlainText()
        self._workflow.invalidate()
        self._result.setPlainText(message)
        # invalidate clears the previous product/report; keep the selection guidance.
        if self._pair_key is not None:
            self._result.setPlainText(f"{self._pairs.count()-1} compatible choices. Select fragments and orientation, then preview. Boundaries are zero-based cut positions; natural unprepared ends are excluded.")

    def _simulate(self):
        from cloning.restriction_plan import selected_product
        self._last = None
        try:
            key=self._inputs()
            if key != self._pair_key:
                self._refresh_pairs()
                return
            choice=self._pairs.currentData()
            if choice is None:
                raise ValueError("Choose a compatible backbone, insert fragment and orientation first")
            a,b,orientation=choice
            v,i=self._backbones[a],self._insert_fragments[b]
            product,report=selected_product(self.core.sequence,v,i,orientation,self._insert.name.text() or "Insert")
            from core.chemistry import ligation_status,site_status
            status=ligation_status("no" if self._dephosphorylate_vector.isChecked() else "yes","no" if self._dephosphorylate_insert.isChecked() else "yes")
            report+='\n'+status
            report+='\nMethylation review: '+', '.join(e+': '+site_status(e,self.core.sequence.chemistry)[1] for e in key[3:5] if e)
            product.comments=report
            self._last=(product,report)
            self._result.setPlainText(report)
            self._ends.setRowCount(2)
            from cloning.restriction_plan import reverse_fragment
            oriented=i if orientation=="Forward" else reverse_fragment(i)
            rows=[("Vector → Insert",v.right_overhang,oriented.left_overhang),
                  ("Insert → Vector",oriented.right_overhang,v.left_overhang)]
            for r,(name,left,right) in enumerate(rows):
                for c,value in enumerate((name,left or "blunt",right or "blunt","Compatible")):
                    self._ends.setItem(r,c,QTableWidgetItem(value))
            self._junction_data=[(name,left or "blunt",right or "blunt") for name,left,right in rows]
        except ValueError as exc:self._result.setPlainText(str(exc))


# =====================================================================
class TAOverhangWidget(QWidget):
    """Draws vector T-overhang ends, insert A-overhang ends and the ligated junctions."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.vec_left = self.vec_right = ""
        self.insert = ""
        self.setMinimumHeight(280)
        theme.subscribe(self.update)

    def set_data(self, vec_left: str, vec_right: str, insert: str):
        self.vec_left, self.vec_right, self.insert = vec_left, vec_right, insert
        self.update()

    def paintEvent(self, e):
        p = QPainter(self)
        p.setRenderHint(QPainter.TextAntialiasing)
        p.fillRect(self.rect(), QColor(theme.c("surface")))
        mono = theme.mono_font(11)
        p.setFont(mono)
        fm = QFontMetrics(mono)
        cw = fm.horizontalAdvance("G")
        text = QColor(theme.c("text")); dim = QColor(theme.c("text_dim"))
        acc_t = QColor(theme.c("warning")); acc_a = QColor(theme.c("success"))
        x = 16
        y = 30
        comp = str.maketrans("ACGTN", "TGCAN")

        def duplex(x, y, top, bot, hi_top: dict[int, QColor] = None, hi_bot: dict[int, QColor] = None, gap_top=(), gap_bot=()):
            for i, ch in enumerate(top):
                col = (hi_top or {}).get(i, text)
                p.setPen(col)
                p.drawText(QPointF(x + i * cw, y), ch if i not in gap_top else " ")
            for i, ch in enumerate(bot):
                col = (hi_bot or {}).get(i, dim)
                p.setPen(col)
                p.drawText(QPointF(x + i * cw, y + fm.height()), ch if i not in gap_bot else " ")
            p.setPen(QPen(QColor(theme.c("border")), 1))
            for i in range(len(top)):
                if i in gap_top or i in gap_bot:
                    continue
                cx = x + i * cw + cw / 2
                p.drawLine(QPointF(cx, y + 3), QPointF(cx, y + fm.height() - fm.ascent() + 2))

        if not self.insert:
            p.setPen(dim)
            p.setFont(theme.ui_font(10))
            p.drawText(self.rect(), Qt.AlignCenter, "Enter a PCR insert to visualise the A/T overhangs")
            return

        vl = self.vec_left[-8:]
        vr = self.vec_right[:8]
        ins = self.insert
        il, ir = ins[:8], ins[-8:]

        p.setPen(dim); p.setFont(theme.ui_font(8))
        p.drawText(QPointF(x, y - 14), "T-vector (3' T overhangs)")
        p.setFont(mono)
        # left vector end: top ...vl + T ; bottom ...rc(vl) with no base under T
        top = vl + "T"
        bot = vl.translate(comp) + " "
        duplex(x, y, top, bot, hi_top={len(top) - 1: acc_t})
        # right vector end: top  (gap) vr ; bottom  T + rc(vr)
        x2 = x + (len(top) + 4) * cw
        top2 = " " + vr
        bot2 = "T" + vr.translate(comp)
        duplex(x2, y, top2, bot2, hi_bot={0: acc_t}, gap_top=(0,))
        p.setPen(dim); p.setFont(theme.ui_font(8))
        p.drawText(QPointF(x, y + 2 * fm.height() + 6), "5'…" + " " * 18 + "3'   ←  vector opened here  →")

        y2 = y + 3 * fm.height() + 30
        p.drawText(QPointF(x, y2 - 14), "PCR insert (Taq adds a 3' A on each strand)")
        p.setFont(mono)
        top3 = il + "…" + ir + "A"
        bot3 = " " + il.translate(comp) + "…" + ir.translate(comp)
        # bottom strand: 3' A on the left (under first base position, shifted)
        bot3 = "A" + il.translate(comp) + "…" + ir.translate(comp) + " "
        # shift: A of bottom strand sits before il on bottom → draw with gap in top at index 0
        top3 = " " + il + "…" + ir + "A"
        duplex(x, y2, top3, bot3, hi_top={len(top3) - 1: acc_a}, hi_bot={0: acc_a}, gap_top=(0,), gap_bot=(len(bot3) - 1,))

        y3 = y2 + 3 * fm.height() + 30
        p.setPen(dim); p.setFont(theme.ui_font(8))
        p.drawText(QPointF(x, y3 - 14), "Ligated product (T·A pairs at both junctions)")
        p.setFont(mono)
        top4 = vl + "T" + il + "…" + ir + "A" + vr
        bot4 = top4.translate(comp)
        hi_t = {len(vl): acc_t, len(vl) + 1 + len(il) + 1 + len(ir): acc_a}
        hi_b = {len(vl): acc_a, len(vl) + 1 + len(il) + 1 + len(ir): acc_t}
        duplex(x, y3, top4, bot4, hi_top=hi_t, hi_bot=hi_b)


class TATab(QWidget):
    product_ready = Signal(object, str)

    def __init__(self, core, seq_viewer_getter, parent=None):
        super().__init__(parent)
        self.core = core
        scroll = QScrollArea(); scroll.setWidgetResizable(True); scroll.setFrameShape(QScrollArea.NoFrame)
        inner = QWidget(); layout = QVBoxLayout(inner)

        vec = QGroupBox("T-vector (this file)")
        vl = QFormLayout(vec)
        self._vec_info = QLabel("No file loaded");self._vec_info.setWordWrap(True)
        vl.addRow(self._vec_info)
        self._pos = QSpinBox(); self._pos.setRange(1, 10_000_000)
        vl.addRow("Open (blunt) at position:", self._pos)
        self._use_enzyme = QCheckBox("…or at a unique blunt cutter:")
        self._enz = _enzyme_combo()
        self._enz.setCurrentText("EcoRV")
        row = QHBoxLayout(); row.addWidget(self._use_enzyme); row.addWidget(self._enz, 1)
        vl.addRow(row)
        layout.addWidget(vec)

        self._method=QComboBox();self._method.addItems(["TA","GC"])
        vl.addRow("Single-tail cloning:",self._method)
        self._prepared=QCheckBox("Use an already prepared linear vector core")
        vl.addRow(self._prepared)
        self._vector_phosphate=QComboBox();self._vector_phosphate.addItems(["unknown","yes","no"])
        self._insert_phosphate=QComboBox();self._insert_phosphate.addItems(["unknown","yes","no"])
        vl.addRow("Vector 5′ phosphates:",self._vector_phosphate)
        vl.addRow("Insert 5′ phosphates:",self._insert_phosphate)
        self._insert = _SeqInput("Insert core (exclude single-stranded tails)", core, seq_viewer_getter)
        layout.addWidget(self._insert)
        self._orient = self._insert.orientation

        b = QPushButton("Simulate TA cloning")
        b.setProperty("primary", "true")
        b.clicked.connect(self._simulate)
        layout.addWidget(b)

        self._viz = TAOverhangWidget()
        layout.addWidget(self._viz)
        self._result = QTextEdit(); self._result.setReadOnly(True); self._result.setFont(theme.mono_font(9))
        self._result.setMaximumHeight(140)
        layout.addWidget(self._result)
        layout.addStretch()
        scroll.setWidget(inner)
        outer = QVBoxLayout(self); outer.setContentsMargins(0, 0, 0, 0); outer.addWidget(scroll)

        self._last=None
        arrange_workflow(self,layout,[vec],[self._insert],[self._viz,self._result],b)

    def refresh(self):
        if self.core.sequence:
            s = self.core.sequence
            self._vec_info.setText(f"{s.name}  •  {len(s):,} bp  •  {s.topology}")
            self._pos.setMaximum(max(1, len(s)))

    def _simulate(self):
        self._last=None
        if not self.core.sequence:
            self._result.setText("Open a vector first.")
            return
        try:
            source=self._insert._source_sequence
            if source is not None and source.seq==self._insert._raw_sequence() and source.file_metadata.get('strandedness')=='single':
                raise ValueError('TA/GC cloning requires a double-stranded insert core; prepare the complementary strand separately.')
            ins=self._insert.sequence()
        except ValueError as exc:self._result.setPlainText(str(exc));return
        if len(ins) < 20:
            self._result.setText("Paste an insert sequence.")
            return
        vec = self.core.sequence
        if self._use_enzyme.isChecked():
            e = _enzyme_name(self._enz)
            if not e:
                self._result.setText("Choose an enzyme.")
                return
            if ENZYME_DB[e]["overhang"] != "blunt":
                self._result.setText(f"{e} is not a blunt cutter.")
                return
            sites = find_sites(vec.seq, e, vec.is_circular,vec.chemistry)
            if len(sites) != 1:
                self._result.setText(f"{e} cuts {len(sites)} times (need exactly 1).")
                return
            pos = sites[0].cut_top
        else:
            pos = self._pos.value() - 1
        from cloning.tail_cloning import plan_tail_cloning
        try:
            product,report=plan_tail_cloning(vec,ins,pos,self._method.currentText(),self._prepared.isChecked(),
                self._vector_phosphate.currentText(),self._insert_phosphate.currentText(),self._insert.name.text() or "Insert")
            self._viz.setVisible(self._method.currentText()=="TA")
            self._viz.set_data(vec.seq[:pos],vec.seq[pos:],ins)
            self._result.setPlainText(report);self._last=(product,report)
            self._junction_data=[("Vector","Insert","3′ T / A" if self._method.currentText()=="TA" else "3′ C / G"),
                                 ("Insert","Vector","Review prepared tails and phosphorylation")]
            self.product_ready.emit(product,report)
        except ValueError as exc:self._result.setPlainText(str(exc))


# =====================================================================
class GoldenGateTab(QWidget):
    product_ready = Signal(object, str)
    def __init__(self, parent=None, core=None):
        super().__init__(parent)
        self.core=core
        scroll = QScrollArea(); scroll.setWidgetResizable(True); scroll.setFrameShape(QScrollArea.NoFrame)
        inner = QWidget(); layout = QVBoxLayout(inner)
        params = QGroupBox("Golden Gate parameters")
        form = QFormLayout(params)
        self._enzyme_combo = QComboBox()
        from ui.golden_gate_options import read_settings
        enzyme_settings=read_settings()
        self._enzyme_combo.addItems(enzyme_settings['enzymes'])
        self._enzyme_combo.setCurrentText(enzyme_settings['default'])
        form.addRow("Type IIS enzyme:", self._enzyme_combo)
        settings_button=QPushButton('Golden Gate Settings…');settings_button.clicked.connect(self._enzyme_settings)
        form.addRow(settings_button)
        self._gg_primer_options=dict(target_tm=60,min_anneal=18,max_anneal=30,clamp='GCGC')
        self._circular = QCheckBox("Circularise product"); self._circular.setChecked(True)
        form.addRow("", self._circular)
        self._input_mode = QComboBox();self._input_mode.addItems(["Prepared Type IIS fragments", "Design PCR primers from templates", "Design assembly from selected fragments"])
        self._input_mode.setToolTip(self._input_mode.currentText());self._input_mode.currentTextChanged.connect(self._input_mode.setToolTip)
        form.addRow("Fragment preparation:",self._input_mode)
        self._terminal_overhangs = QCheckBox("Reuse terminal template bases")
        self._terminal_overhangs.setToolTip("Use existing terminal bases rather than adding fusion overhang bases to each template")
        form.addRow(self._terminal_overhangs)
        self._ligation_data = None
        matrix_button = QPushButton("Load measured ligation data…");matrix_button.clicked.connect(self._load_ligation_data)
        form.addRow(matrix_button)
        self._matrix_label=QLabel("No measured dataset: fidelity is unavailable");self._matrix_label.setWordWrap(True)
        form.addRow(self._matrix_label)
        layout.addWidget(params)
        info = QLabel("Each fragment must contain the enzyme site at both ends; adjacent overhangs must match (3 nt for SapI, 4 nt otherwise). Input fragments must be in their intended forward orientation.")
        info.setProperty("role", "dim"); info.setWordWrap(True)
        layout.addWidget(info)
        self._table = QTableWidget(0, 4)
        self._table.setHorizontalHeaderLabels(["Name", "Sequence / template", "Left overhang", "Right overhang"])
        self._table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self._table.setMinimumHeight(120)
        layout.addWidget(self._table)
        row = QGridLayout()
        b_add = QPushButton("+ Add fragment"); b_add.clicked.connect(self._add_row)
        b_del = QPushButton("Remove"); b_del.clicked.connect(self._del_row)
        row.addWidget(b_add,0,0); row.addWidget(b_del,0,1)
        fill=QPushButton("Fill overhangs");fill.clicked.connect(self._fill_overhangs);row.addWidget(fill,0,2)
        fill.setToolTip("Fill unique non-palindromic overhangs; this is not empirical fidelity optimization")
        load=QPushButton("From files…");load.clicked.connect(self._load_files);row.addWidget(load,1,0)
        for column,(label,delta) in enumerate([("Move Up",-1),("Move Down",1)]):
            move=QPushButton(label);move.clicked.connect(lambda checked=False,d=delta:self._move(d));row.addWidget(move,2,column)
        flip=QPushButton("Reverse complement");flip.clicked.connect(self._flip);row.addWidget(flip,1,1,1,2)
        layout.addLayout(row)
        btn = QPushButton("Simulate Golden Gate"); btn.setProperty("primary", "true")
        btn.clicked.connect(self._simulate)
        layout.addWidget(btn)
        self._last = None
        self._show_btn = QPushButton("Show assembled product")
        self._show_btn.setEnabled(False)
        self._show_btn.clicked.connect(self._show_product)
        layout.addWidget(self._show_btn)
        self._result = QTextEdit(); self._result.setReadOnly(True); self._result.setFont(theme.mono_font(9))
        layout.addWidget(self._result)
        self._primers=QTableWidget(0,3);self._primers.setHorizontalHeaderLabels(["Primer", "Sequence (5′→3′)", "Tm anneal"])
        self._primers.horizontalHeaderItem(2).setToolTip('Estimated Tm of the template-binding segment, in °C; added tails are excluded.')
        self._primers.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch)
        self._primers.setColumnWidth(0,100);self._primers.setColumnWidth(2,75)
        self._primers.setEditTriggers(QTableWidget.DoubleClicked|QTableWidget.EditKeyPressed);self._primers.setMinimumHeight(120)
        self._primers.itemChanged.connect(self._rename_gg_primer)
        from ui.primer_sequence_delegate import PrimerSequenceDelegate
        self._primers.setItemDelegateForColumn(1,PrimerSequenceDelegate(self._primers))
        self._primers.setSelectionBehavior(QTableWidget.SelectRows);self._primers.setSelectionMode(QTableWidget.SingleSelection)
        self._primers.cellDoubleClicked.connect(lambda row,col:self._inspect_designed(row) if col else None)
        self._primer_details=QPushButton('Primer Details…');self._primer_details.setEnabled(False);self._primer_details.clicked.connect(lambda:self._inspect_designed())
        self._primer_export=QPushButton("Export designed primers…");self._primer_export.setEnabled(False)
        self._primer_export.clicked.connect(self._export_primers)
        layout.addStretch()
        scroll.setWidget(inner)
        outer = QVBoxLayout(self); outer.setContentsMargins(0, 0, 0, 0); outer.addWidget(scroll)
        self._show_btn.hide()
        info.setText("Prepared mode uses existing inward-facing enzyme sites. PCR design mode uses the left/right overhang columns. Added fusion bases remain in the construct; enable terminal reuse for existing overhang bases. Unique-overhang filling is a sequence heuristic, not a fidelity optimization.")
        self._scarless_plan=None;self._gg_offsets=None;self._gg_offsets_key=None
        choose_primers=QPushButton('Choose PCR Primers…');choose_primers.clicked.connect(self._choose_gg_primers)
        self._choose_gg_primers_button=choose_primers
        self._adjust_overhangs=QPushButton('Adjust Overhangs…');self._adjust_overhangs.clicked.connect(self._adjust_gg_overhangs)
        self._prepared_components=QTableWidget(0,4);self._prepared_components.setHorizontalHeaderLabels(['Fragment','Left overhang','Right overhang','PCR size'])
        self._prepared_components.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        self._prepared_components.setEditTriggers(QTableWidget.NoEditTriggers);self._prepared_components.setSelectionBehavior(QTableWidget.SelectRows)
        self._prepared_components.setMaximumHeight(170);self._prepared_components.cellDoubleClicked.connect(lambda row,col:self._inspect_gg_prepared(row))
        self._inspect_prepared=QPushButton('Inspect Prepared DNA…');self._inspect_prepared.clicked.connect(lambda:self._inspect_gg_prepared(self._prepared_components.currentRow()))
        self._copy_gg_primers=QPushButton('Copy All Primer Data');self._copy_gg_primers.clicked.connect(self._copy_gg_primer_data)
        arrange_workflow(self,layout,[],[params,info,self._table,row],[choose_primers,self._adjust_overhangs,self._prepared_components,self._inspect_prepared,self._primers,self._copy_gg_primers,self._primer_details,self._primer_export,self._result],btn)
        from ui.gibson_diagram import GibsonAssemblyDiagram
        self._gg_diagram=GibsonAssemblyDiagram();self._gg_diagram.setAccessibleName('Golden Gate prepared-fragment assembly diagram')
        self._gg_diagram.setToolTip('Click a fragment to inspect its PCR product and Type IIS digestion product.')
        self._gg_diagram.component_clicked.connect(self._inspect_gg_prepared)
        self._gg_diagram_scroll=QScrollArea();self._gg_diagram_scroll.setFrameShape(QScrollArea.NoFrame);self._gg_diagram_scroll.setWidgetResizable(True)
        self._gg_diagram_scroll.setWidget(self._gg_diagram);self._gg_diagram_scroll.setFixedHeight(138)
        self._workflow.previews[-1].parentWidget().layout().insertWidget(1,self._gg_diagram_scroll)
        self._workflow.previews[0].detect_button.show();self._workflow.previews[0].detect_features_requested.connect(self._detect_gg_features)
        self._table.currentCellChanged.connect(self._preview_fragment)
        self._table.itemChanged.connect(self._preview_fragment)
        self._workflow.fragment_map.region_selected.connect(self._select_gg_region)
        self._workflow.fragment_map.feature_clicked.connect(self._select_gg_feature)
        self._input_mode.currentIndexChanged.connect(self._gg_mode_changed);self._gg_mode_changed()
        from ui.golden_gate_mixed_workspace import GoldenGateMixedWorkspace
        self.mixed=GoldenGateMixedWorkspace(self)

    def _select_gg_feature(self,feature):
        if feature is None or self._input_mode.currentIndex()!=2:return
        if hasattr(self,'mixed') and self.mixed.preparation_at(self._table.currentRow())=='digest':return
        from core.cloning_regions import selection_arc
        source=self._fragment_source(self._table.currentRow())
        if source is None:return
        arc=selection_arc(feature.parts or [(feature.start,feature.end)],len(source),source.is_circular)
        if arc is None:self._workflow.status.setText('Select a contiguous fragment region; this feature has separate parts.');return
        self._select_gg_region(*arc)

    def _detect_gg_features(self,vector=False):
        from core.engine import CoreEngine
        from ui.feature_library_dialog import FeatureLibraryDialog
        source=self.golden.source() if vector else self._fragment_source(self._table.currentRow())
        if source is None:self._workflow.status.setText('Choose DNA before detecting common features.');return
        core=CoreEngine();core.set_sequence(source.clone());before=core.sequence.to_dict()
        dialog=FeatureLibraryDialog(core,parent=self,auto_detect=True)
        canvas=self.golden.canvas if vector else self._workflow.fragment_map
        dialog.position_requested.connect(canvas.flash)
        try:dialog.exec()
        finally:dialog.cleanup();dialog.deleteLater()
        if core.sequence.to_dict()==before:return
        if vector:
            detected=core.sequence
            if self.golden.input.orientation.currentIndex():
                from core.sequence_orientation import orient_sequence
                detected=orient_sequence(detected,'reverse_complement')
            self.golden.input._source_sequence=detected;self.golden.input.source_changed.emit()
        else:
            from copy import deepcopy
            item=self._table.item(self._table.currentRow(),1);metadata=item.data(Qt.UserRole)
            metadata=deepcopy(metadata) if isinstance(metadata,dict) and metadata.get('sequence')==source.seq else dict(sequence=source.seq)
            metadata.update(source=core.sequence.to_dict(),chemistry=core.sequence.chemistry);item.setData(Qt.UserRole,metadata)

    def _rename_gg_primer(self,item):
        primers=getattr(self,'_planned_primers',[])
        if item.column()!=0 or not 0<=item.row()<len(primers) or not hasattr(self,'_workflow') or not self._workflow._current_preview():return
        name=item.text().strip();p=primers[item.row()]
        if name==p.name:return
        if not name:
            self._primers.blockSignals(True);item.setText(p.name);self._primers.blockSignals(False);return
        p.name=name
        if self._scarless_plan is not None:self._scarless_plan.product_primers[item.row()].name=name
        item.setToolTip(name)
        if self._scarless_plan is not None:self._workflow.refresh_sources();self._preview_fragment()

    def _copy_gg_primer_data(self):
        if not self._workflow._current_preview():return
        primers=getattr(self,'_planned_primers',[])
        if not primers:return
        clean=lambda value:str(value).replace('\t',' ').replace('\n',' ').replace('\r',' ')
        lines=['Name\tSequence (5′→3′)\tLength\t5′ tail\tAnnealing segment\tAnnealing Tm (°C)']
        lines.extend('\t'.join(map(clean,(p.name,p.sequence,len(p.sequence),p.overlap_region,p.annealing_region,f'{p.tm_annealing:.1f}'))) for p in primers)
        QApplication.clipboard().setText('\n'.join(lines))

    def _gg_source_overlay(self,source,row=None,vector=False):
        plan=self._scarless_plan;golden=getattr(self,'golden',None)
        if plan is None or source is None:return source
        if vector:
            if golden is None or not golden.active() or plan.direct_vector is not None:return source
            index=0;mode=golden.opening.currentIndex();a=golden.input.start.value()-1;b=golden.input.end.value() if mode==1 else a
            ranges=[(0,len(source))] if mode==2 else [(b,len(source)),(0,a)]
        else:
            row=self._table.currentRow() if row is None else row
            if not 0<=row<self._table.rowCount():return source
            index=row+int(golden is not None and golden.active());item=self._table.item(row,1);metadata=item.data(Qt.UserRole)
            ranges=metadata.get('gg_region') if isinstance(metadata,dict) and metadata.get('sequence')==source.seq else None
            ranges=ranges or [(0,len(source))]
        if not 0<=index<len(plan.sources):return source
        overlay=source.clone();overlay._gge_preview_origin=getattr(source,'_gge_preview_origin',source)
        for strand,p in zip((1,-1),plan.primer_pairs[index]):
            lo=plan.trims[index][0] if strand==1 else plan.trims[index][1]-len(p.annealing_region);hi=lo+len(p.annealing_region)
            positions=[];offset=0
            for a,b in ranges:
                size=b-a;start=max(0,lo-offset);end=min(size,hi-offset)
                if start<end:positions.extend(range(a+start,a+end))
                offset+=size
            if len(positions)!=len(p.annealing_region) or any(y!=(x+1)%len(source) for x,y in zip(positions,positions[1:])):continue
            if not source.is_circular and positions[-1]<positions[0]:continue
            overlay.primers.append(CorePrimer(name=p.name,sequence=p.sequence,start=positions[0],end=positions[0]+len(positions),strand=strand,tm=p.tm_annealing,description='Planned Golden Gate PCR primer overlay; original source document is unchanged.'))
        return overlay

    def _invalidate_extra_preview(self):
        self._scarless_plan=None;self._prepared_components.setRowCount(0);self._inspect_prepared.setEnabled(False)
        if hasattr(self,'mixed'):self.mixed.plan=None
        for control in (self._primers,self._primer_details,self._primer_export,self._copy_gg_primers,self._choose_gg_primers_button):control.show()
        if hasattr(self,'_gg_diagram'):self._gg_diagram.set_plan(None)

    def _update_gg_enzyme_sites(self):
        enzyme=self._enzyme_combo.currentText()
        for preview in self._workflow.previews:
            source=preview.map.sequence
            preview.set_enzyme_sites(find_sites(source.seq,enzyme,source.is_circular,source.chemistry) if source is not None else [])

    def _select_gg_region(self,start,end):
        if self._input_mode.currentIndex()!=2:return
        if hasattr(self,'mixed') and self.mixed.preparation_at(self._table.currentRow())=='digest':return
        from copy import deepcopy
        row=self._table.currentRow();source=self._fragment_source(row)
        if source is None:return
        from core.cloning_regions import region_intervals
        try:ranges=region_intervals(len(source),start+1,end,source.is_circular)
        except ValueError:return
        item=self._table.item(row,1);metadata=item.data(Qt.UserRole)
        metadata=deepcopy(metadata) if isinstance(metadata,dict) and metadata.get('sequence')==source.seq else dict(sequence=source.seq,source=source.to_dict(),chemistry=source.chemistry)
        metadata['gg_region']=[list(pair) for pair in ranges];item.setData(Qt.UserRole,metadata)
        self._workflow.fragment_map.set_selection_parts(ranges)

    def _selected_gg_source(self,row):
        source=self._fragment_source(row)
        if source is None:return None
        if source.file_metadata.get('strandedness')=='single':raise ValueError('Golden Gate requires double-stranded input fragments.')
        item=self._table.item(row,1);metadata=item.data(Qt.UserRole)
        if isinstance(metadata,dict) and metadata.get('sequence')==source.seq and metadata.get('gg_region'):
            from core.cloning_annotations import transfer_segments
            ranges=metadata['gg_region'];selected=Sequence(name=source.name,seq=''.join(source.seq[a:b] for a,b in ranges),topology='linear')
            segments=[];offset=0
            for a,b in ranges:segments.append((a,b,offset,1));offset+=b-a
            transfer_segments(source,selected,segments,report_outside=True)
            return selected
        return source

    def _gg_mode_changed(self,*_):
        scarless=self._input_mode.currentIndex()==2
        golden=getattr(self,'golden',None)
        preview=next(p for p in self._workflow.previews if p.map is self._workflow.fragment_map)
        preview.coordinate_input=scarless;preview.origin_input=scarless
        preview._hint='Select a contiguous donor region, including one circular-origin arc, to define the fragment.' if scarless else 'Read-only source preview. Select bases to inspect this input sequence.'
        preview.notice.setText(preview._hint)
        if scarless and golden is None:
            self.activate_mode(2);golden=self.golden
        if not scarless and golden is not None and golden.active():golden.mode.setCurrentIndex(2)
        self._terminal_overhangs.setEnabled(self._input_mode.currentIndex()==1)
        for col in (2,3):self._table.setColumnHidden(col,scarless)
        for widget in (self._adjust_overhangs,self._prepared_components,self._inspect_prepared):widget.setVisible(scarless)
        self._gg_diagram_scroll.setVisible(scarless)

    def _gg_sources_key(self):
        sources=[self._selected_gg_source(row) for row in range(self._table.rowCount())]
        if not sources or any(source is None for source in sources):raise ValueError('Add DNA to every fragment row before choosing overhangs.')
        golden=getattr(self,'golden',None)
        if golden is not None and golden.active():
            backbone,origin,parent=golden.backbone();sources.insert(0,backbone)
        return sources,(self._enzyme_combo.currentText(),self._circular.isChecked(),tuple((s.name,s.seq) for s in sources),bool(golden is not None and golden.active() and golden.direct_digest is not None))

    def activate_mode(self,index):
        if getattr(self,'golden',None) is None:
            from ui.golden_gate_vector import GoldenGateVectorWorkspace
            self.golden=GoldenGateVectorWorkspace(self)
        self._input_mode.setCurrentIndex(2)
        self.golden.set_mode(index)

    def _adjust_gg_overhangs(self):
        if hasattr(self,'mixed') and self.mixed.enabled():self.mixed.adjust();return
        from ui.golden_gate_junctions import GoldenGateJunctionDialog
        try:
            sources,key=self._gg_sources_key()
            fixed={0:len(self.golden.direct_digest.overhang_right),len(sources)-1:0} if getattr(self,'golden',None) is not None and self.golden.active() and self.golden.direct_digest is not None else None
            dialog=GoldenGateJunctionDialog(sources,key[0],key[1],self._gg_offsets if self._gg_offsets_key==key else None,self,fixed=fixed)
        except ValueError as error:self._result.setPlainText(str(error));return
        if dialog.exec():
            self._gg_offsets=dialog.offsets;self._gg_offsets_key=key;self._workflow.preview()
        dialog.deleteLater()

    def _inspect_gg_prepared(self,row):
        if self._scarless_plan is None or not self._workflow._current_preview():return
        row=max(0,row)
        if row>=len(self._scarless_plan.sources):return
        from PySide6.QtWidgets import QDialog
        from ui.cloning_preview import CloningPreview
        from cloning.golden_gate_scarless import prepared_document
        dialog=QDialog(self);dialog.setWindowTitle('Prepared Golden Gate DNA');dialog.resize(980,680)
        layout=QVBoxLayout(dialog);tabs=QTabWidget();layout.addWidget(tabs,1)
        input_title=('Input Vector' if row==0 and self._scarless_plan.direct_vector is not None else 'Input Fragment') if not self._scarless_plan.primer_pairs[row] else 'PCR Product'
        for digested,title in ((False,input_title),(True,'Digested Fragment')):
            view=CloningPreview(coordinate_input=False);model=prepared_document(self._scarless_plan,row,digested=digested);view.map.set_sequence(model);view.sync_source()
            enzyme=self._scarless_plan.enzyme;view.set_enzyme_sites(find_sites(model.seq,enzyme,model.is_circular,model.chemistry));tabs.addTab(view,title)
        close=QPushButton('Close');close.clicked.connect(dialog.reject);layout.addWidget(close)
        dialog.exec();dialog.deleteLater()

    def _display_gg_primers(self,primers,contexts):
        self._designed=list(primers);self._planned_primers=list(primers);self._primer_contexts=contexts
        for row,p in enumerate(primers):
            self._primers.insertRow(row)
            for col,value in enumerate((p.name,p.sequence,f'{p.tm_annealing:.1f} °C')):
                item=QTableWidgetItem(value);item.setToolTip(value)
                if col:item.setFlags(item.flags()&~Qt.ItemIsEditable)
                if col==1:
                    item.setData(Qt.UserRole,{'tail_length':len(p.overlap_region)})
                    item.setToolTip(f'Added 5′ tail: {p.overlap_region}\nTemplate-binding segment: {p.annealing_region}\nDouble-click for primer details.')
                self._primers.setItem(row,col,item)
        self._primer_export.setEnabled(bool(primers));self._primer_details.setEnabled(bool(primers))

    def _simulate_scarless(self):
        if hasattr(self,'mixed') and self.mixed.enabled():self.mixed.simulate();return
        from cloning.golden_gate_scarless import plan_scarless
        sources,key=self._gg_sources_key()
        golden=getattr(self,'golden',None);origin=0;parent=None
        if golden is not None and golden.active():
            if not self._circular.isChecked():raise ValueError('Vector insertion creates a circular product. Enable circular assembly or choose fragment assembly.')
            backbone,origin,parent=golden.backbone()
        plan=plan_scarless(sources,key[0],circular=key[1],offsets=self._gg_offsets if self._gg_offsets_key==key else None,ligation_data=self._ligation_data,origin=origin,direct_vector=golden.direct_digest if golden is not None and golden.active() else None,vector_present=golden is not None and golden.active(),**self._gg_primer_options)
        if parent is not None:plan.parent_sources=[parent]
        row_parents=[]
        for row in range(self._table.rowCount()):
            full=self._fragment_source(row);selected=self._selected_gg_source(row)
            row_parents.append(full if full is not None and selected is not None and full.seq!=selected.seq else None)
        plan.parent_sources=([parent] if parent is not None else [])+row_parents
        if parent is not None:plan.report+='\n'+sources[0].comments;plan.product.comments=plan.report
        self._scarless_plan=plan;self._gg_offsets_key=key;self._gg_offsets=[k for k,s in plan.junctions]
        self._display_gg_primers(plan.primers,plan.contexts)
        self._prepared_components.horizontalHeaderItem(3).setText('Input size' if plan.direct_vector is not None else 'PCR size')
        self._prepared_components.setRowCount(len(plan.prepared))
        engine=GoldenGateAssembly(key[0])
        for row,(name,dna) in enumerate(plan.prepared):
            fragment,issues=engine.process_fragment(name,dna)
            for col,value in enumerate((name,fragment.overhang_5p,fragment.overhang_3p,f'{len(dna):,} bp')):
                item=QTableWidgetItem(value);item.setToolTip(value);self._prepared_components.setItem(row,col,item)
        from types import SimpleNamespace
        components=[SimpleNamespace(source=s,vector=parent is not None and i==0) for i,s in enumerate(plan.sources)]
        steps=[dict(kind=('Direct ' if plan.direct_vector is not None and i==0 else 'PCR / ')+key[0]+' digest',sequence=engine.process_fragment(name,dna)[0].insert) for i,(name,dna) in enumerate(plan.prepared)]
        adapter=SimpleNamespace(components=components,preparation_steps=steps,junctions=[('','',s) for k,s in plan.junctions],junction_labels=[s+' · 5′ overhang'+(' · closure' if key[1] and i==len(plan.junctions)-1 else ' →') for i,(k,s) in enumerate(plan.junctions)],report=lambda:plan.report)
        self._gg_diagram.set_plan(adapter)
        self._result.setPlainText(plan.report);self._last=(plan.product,plan.report);self._show_btn.setEnabled(True)
        self._inspect_prepared.setEnabled(True)

    def _preview_fragment(self,*_):
        if hasattr(self,'mixed'):self.mixed.sync()
        # Fusion-end edits and column navigation do not change the source DNA.
        # Keep the inspected bases/scroll position instead of rebuilding its view.
        if len(_)==1 and isinstance(_[0],QTableWidgetItem):
            if _[0].column() in (2,3) or _[0].row()!=self._table.currentRow():return
        if len(_)==4 and _[0]==_[2] and self._workflow.fragment_map.sequence is not None:return
        self._workflow.fragment_map.set_sequence(self._gg_source_overlay(self._fragment_source(self._table.currentRow())))
        item=self._table.item(self._table.currentRow(),1);metadata=item.data(Qt.UserRole) if item else None
        if self._input_mode.currentIndex()==2 and isinstance(metadata,dict) and metadata.get('gg_region') and metadata.get('sequence')==(self._fragment_source(self._table.currentRow()).seq if self._fragment_source(self._table.currentRow()) else ''):
            self._workflow.fragment_map.set_selection_parts(metadata['gg_region'])
        for preview in self._workflow.previews:preview.sync_source()
        self._update_gg_enzyme_sites()

    def _enzyme_settings(self):
        from ui.golden_gate_options import GoldenGateEnzymesDialog
        dialog=GoldenGateEnzymesDialog(self)
        if dialog.exec():
            previous=self._enzyme_combo.currentText();self._enzyme_combo.blockSignals(True)
            self._enzyme_combo.clear();self._enzyme_combo.addItems(dialog.value['enzymes'])
            self._enzyme_combo.setCurrentText(previous if previous in dialog.value['enzymes'] else dialog.value['default'])
            self._enzyme_combo.blockSignals(False);self._workflow.invalidate()
        dialog.deleteLater()

    def _choose_gg_primers(self):
        from ui.golden_gate_options import GoldenGatePrimerOptions
        dialog=GoldenGatePrimerOptions(self,self)
        if dialog.exec():
            self._gg_primer_options=dialog.value
            if self._input_mode.currentIndex()!=2:self._input_mode.setCurrentIndex(1)
            self._workflow.preview()
        dialog.deleteLater()

    def _fragment_source(self,row):
        from copy import deepcopy
        if not 0<=row<self._table.rowCount():return None
        name=self._table.item(row,0);item=self._table.item(row,1)
        try:seq=clean_sequence(item.text()) if item else ''
        except ValueError:return None
        if not seq:return None
        metadata=item.data(Qt.UserRole)
        if isinstance(metadata,dict) and metadata.get('sequence')==seq and isinstance(metadata.get('source'),dict):
            model=Sequence.from_dict(deepcopy(metadata['source']))
            if model.seq==seq:
                model.name=name.text() if name else 'Fragment';return model
        chemistry=deepcopy(metadata.get('chemistry',{})) if isinstance(metadata,dict) and metadata.get('sequence')==seq else {}
        if chemistry:
            from core.chemistry import validate_chemistry
            chemistry=validate_chemistry(chemistry)
        return Sequence(name=name.text() if name else 'Fragment',seq=seq,topology='linear',chemistry=chemistry)

    def _inspect_designed(self,row=None,column=None):
        from ui.cloning_primer_dialog import inspect_designed_primer
        inspect_designed_primer(self,row)

    def _load_files(self):
        from PySide6.QtWidgets import QFileDialog
        from core.cloning_annotations import load_cloning_source
        paths,_=QFileDialog.getOpenFileNames(self,"Add Golden Gate fragments","","DNA (*.gge *.dna *.gb *.gbk *.fa *.fasta)")
        try:
            parts=[load_cloning_source(path) for path in paths]
            blanks=[row for row in range(self._table.rowCount()) if not self._table.item(row,1) or not self._table.item(row,1).text().strip()]
            if self._table.rowCount()+max(0,len(parts)-len(blanks))>30:raise ValueError('At most 30 fragment rows are supported. No files were loaded; remove unused rows or load fewer files.')
            blocked=self._table.blockSignals(True)
            try:
                targets=[]
                for index,seq in enumerate(parts):
                    if index<len(blanks):row=blanks[index]
                    else:self._add_row();row=self._table.rowCount()-1
                    targets.append(row)
                    self._table.setItem(row,0,QTableWidgetItem(seq.name));self._table.setItem(row,1,QTableWidgetItem(seq.seq))
                    from copy import deepcopy
                    preparation='pcr'
                    if hasattr(self,'mixed'):
                        from cloning.golden_gate_mixed import inspect_direct
                        try:inspect_direct(seq,self._enzyme_combo.currentText());preparation='digest'
                        except ValueError:pass
                    self._table.item(row,1).setData(Qt.UserRole,deepcopy({"sequence":seq.seq,"chemistry":seq.chemistry,"source":seq.to_dict(),'gg_preparation':preparation}))
                if targets:self._table.setCurrentCell(targets[-1],0)
            finally:self._table.blockSignals(blocked)
            if parts:self._workflow.invalidate();self._preview_fragment()
        except (OSError,ValueError) as exc:QMessageBox.warning(self,"Cannot load fragments",str(exc))

    def _move(self,delta):
        row=self._table.currentRow();target=row+delta
        if not 0<=target<self._table.rowCount():return
        blocked=self._table.blockSignals(True)
        try:
            for column in range(4):
                first=self._table.takeItem(row,column);second=self._table.takeItem(target,column)
                self._table.setItem(row,column,second);self._table.setItem(target,column,first)
            self._table.setCurrentCell(target,0)
        finally:self._table.blockSignals(blocked)
        self._workflow.invalidate();self._preview_fragment()

    def _flip(self):
        row=self._table.currentRow();item=self._table.item(row,1)
        if item:
            try:
                old=clean_sequence(item.text());metadata=item.data(Qt.UserRole)
                model=self._fragment_source(row)
                from core.sequence_orientation import orient_sequence
                oriented=orient_sequence(model,'reverse_complement') if model is not None else None
                if oriented is None:return
                if isinstance(metadata,dict) and metadata.get("sequence")==old:
                    metadata=dict(metadata,sequence=oriented.seq,source=oriented.to_dict(),chemistry=oriented.chemistry)
                    if metadata.get('gg_region'):metadata['gg_region']=[[len(old)-b,len(old)-a] for a,b in reversed(metadata['gg_region'])]
                left,right=self._table.item(row,2),self._table.item(row,3)
                a,b=left.text() if left else "",right.text() if right else ""
                blocked=self._table.blockSignals(True)
                try:
                    item.setText(oriented.seq);item.setData(Qt.UserRole,metadata)
                    self._table.setItem(row,2,QTableWidgetItem(reverse_complement(b)))
                    self._table.setItem(row,3,QTableWidgetItem(reverse_complement(a)))
                finally:self._table.blockSignals(blocked)
                self._workflow.invalidate()
                evidence=getattr(oriented,'_orientation_summary',{})
                if evidence.get('verified_coding_features') or evidence.get('review_coding_features'):
                    self._result.setPlainText(f"Source reverse-complemented. Programmed translations verified in {evidence.get('verified_coding_features',0)} {'feature' if evidence.get('verified_coding_features')==1 else 'features'}; {evidence.get('review_coding_features',0)} retain translation review markers. Preview the product again before assembly.")
            except ValueError as exc:self._result.setPlainText(str(exc))
        self._preview_fragment()

    def _add_row(self):
        r = self._table.rowCount()
        self._table.insertRow(r)
        self._table.setItem(r, 0, QTableWidgetItem(f"Part{r + 1}"))
        self._table.setItem(r, 1, QTableWidgetItem(""))
        self._table.setItem(r, 2, QTableWidgetItem(""))
        self._table.setItem(r, 3, QTableWidgetItem(""))
        self._table.setCurrentCell(r,0)

    def _fill_overhangs(self):
        from itertools import product
        from cloning.gibson import _rc
        from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
        width=GOLDEN_GATE_ENZYMES[self._enzyme_combo.currentText()]["overhang"]
        chosen=[]
        needed=self._table.rowCount()+(0 if self._circular.isChecked() else 1)
        for bases in product("ACGT",repeat=width):
            s="".join(bases)
            if s==_rc(s) or _rc(s) in chosen or len(set(s))<2:continue
            chosen.append(s)
            if len(chosen)>=needed:break
        if not needed:return
        if len(chosen)<needed:
            self._result.setPlainText("Too many junctions for unique non-complementary overhangs");return
        for r in range(self._table.rowCount()):
            self._table.setItem(r,2,QTableWidgetItem(chosen[r]))
            self._table.setItem(r,3,QTableWidgetItem(chosen[(r+1)%len(chosen)]))

    def _load_ligation_data(self):
        from PySide6.QtWidgets import QFileDialog
        from cloning.golden_gate_design import load_ligation_data
        path,_=QFileDialog.getOpenFileName(self,"Measured ligation counts (see cloning guide)","","Ligation data (*.json)")
        if not path:return
        try:
            data=load_ligation_data(path)
            self._ligation_data=data;self._matrix_label.setText(f"{data['source']} · {data['conditions']}")
            self._workflow.invalidate()
        except (OSError,ValueError) as exc:QMessageBox.warning(self,"Cannot load ligation data",str(exc))

    def _export_primers(self):
        from PySide6.QtWidgets import QFileDialog
        from core.protein import _atomic_text
        if not getattr(self,"_designed",None):return
        path,_=QFileDialog.getSaveFileName(self,"Export Golden Gate primers","Golden_Gate_primers.fasta","FASTA (*.fasta)")
        if path:
            try:_atomic_text(path,"".join(f">{p.name.replace(chr(10),' ').replace(chr(13),' ')}\n{p.sequence}\n" for p in self._designed))
            except OSError as exc:QMessageBox.warning(self,"Cannot export primers",str(exc))

    def _del_row(self):
        r = self._table.currentRow()
        if r >= 0:
            self._table.removeRow(r)

    def _simulate(self):
        self._last=None
        self._show_btn.setEnabled(False)
        self._designed=[];self._planned_primers=[];self._primer_contexts=[];self._primers.setRowCount(0);self._primer_export.setEnabled(False);self._primer_details.setEnabled(False)
        self._scarless_plan=None;self._prepared_components.setRowCount(0)
        if any(source is not None and source.file_metadata.get('strandedness')=='single' for source in (self._fragment_source(row) for row in range(self._table.rowCount()))):
            self._result.setPlainText('Golden Gate requires double-stranded input fragments.');return
        if self._input_mode.currentIndex()==2:
            try:self._simulate_scarless()
            except ValueError as error:self._result.setPlainText(str(error))
            return
        frags = []
        for r in range(self._table.rowCount()):
            n = self._table.item(r, 0); s = self._table.item(r, 1)
            seq = clean_sequence(s.text()) if s else ""
            if not seq:
                self._result.setPlainText(f"Fragment {r+1} is empty. Add DNA or remove its row.");return
            frags.append((n.text() if n else f"F{r}", seq))
        if not frags:
            self._result.setText("Add fragments with enzyme recognition sites.")
            return
        try:
            engine = GoldenGateAssembly(enzyme=self._enzyme_combo.currentText())
            warnings=[]
            if self._input_mode.currentIndex()==0:
                from core.chemistry import site_status
                for row,(name,seq) in enumerate(frags):
                    item=self._table.item(row,1);metadata=item.data(Qt.UserRole) if item else None
                    chemistry=metadata.get("chemistry",{}) if isinstance(metadata,dict) and metadata.get("sequence")==seq else {}
                    status,note=site_status(self._enzyme_combo.currentText(),chemistry)
                    if status=="blocked":raise ValueError(f"{name}: {note}")
                    if status=="unknown":warnings.append(f"{name}: {note}")
            if self._input_mode.currentIndex()==1:
                from cloning.golden_gate_design import prepare_golden_gate
                parts=[]
                for r,(name,seq) in enumerate(frags):
                    left,right=self._table.item(r,2),self._table.item(r,3)
                    parts.append((name,seq,left.text().strip().upper() if left else "",right.text().strip().upper() if right else ""))
                frags,primers,warnings=prepare_golden_gate(parts,self._enzyme_combo.currentText(),terminal_overhangs=self._terminal_overhangs.isChecked(),**self._gg_primer_options)
                self._designed=primers
                from core.designed_primer_review import paired_template_contexts
                self._planned_primers=list(primers);self._primer_contexts=paired_template_contexts(primers,[(name,seq) for name,seq,_,_ in parts])
                for r,p in enumerate(primers):
                    self._primers.insertRow(r)
                    for c,value in enumerate((p.name,p.sequence,f"{p.tm_annealing:.1f} °C")):
                        item=QTableWidgetItem(value)
                        if c:item.setFlags(item.flags()&~Qt.ItemIsEditable)
                        item.setToolTip(value)
                        if c==1:
                            item.setData(Qt.UserRole,{'tail_length':len(p.overlap_region)})
                            item.setToolTip(f'Added 5′ tail: {p.overlap_region}\nTemplate-binding segment: {p.annealing_region}\nDouble-click for primer details.')
                        self._primers.setItem(r,c,item)
                self._primer_export.setEnabled(True)
                self._primer_details.setEnabled(bool(primers))
        except ValueError as e:
            self._result.setText(str(e)); return
        result = engine.simulate(frags, circular=self._circular.isChecked())
        self._primer_details.setEnabled(result.success and bool(getattr(self,'_planned_primers',[])))
        self._show_btn.setEnabled(result.success)
        from cloning.golden_gate_design import fidelity_report
        overhangs=[f.overhang_5p for f in (result.fragments if self._circular.isChecked() else result.fragments[1:])]
        report=result.report()+"\n\n"+"\n".join(warnings)+"\n\n"+fidelity_report(overhangs,self._ligation_data)
        self._result.setPlainText(report)
        if result.success:
            product=result.to_sequence(circular=self._circular.isChecked());product.comments=report
            from core.cloning_annotations import transfer_golden_gate
            try:
                counts=transfer_golden_gate(result,product,[self._fragment_source(row) for row in range(self._table.rowCount())],pcr=self._input_mode.currentIndex()==1,terminal_overhangs=self._terminal_overhangs.isChecked())
            except ValueError as error:
                self._result.setPlainText('Cannot verify annotation placement: '+str(error));self._show_btn.setEnabled(False);self._primer_details.setEnabled(False);return
            report+=f"\nAnnotations retained: {counts['features']} features, {counts['primers']} primers."
            if counts['omitted']:report+=f"\n{counts['omitted']} cut, invalid or duplicated-overlap annotations omitted; partial features are not inferred."
            if counts['translation_review']:report+=f"\n{counts['translation_review']} features require positional-qualifier review before translation."
            if self._input_mode.currentIndex()==1:
                from core.chemistry import default_chemistry
                product.chemistry=default_chemistry();product.chemistry.update(dam="no",dcm="no",cpg="no")
                report+='\nPCR-prepared fragments are modeled as unmethylated; Type IIS cuts provide 5′ phosphates. Reaction-specific chemistry is not simulated.'
            product.comments=report
            self._last=(product,report)
            self._junction_data=[(f.name,"Left / right ends",f"{f.overhang_5p} / {f.overhang_3p}") for f in result.fragments]


# =====================================================================
    def _show_product(self):
        if self._last:self.product_ready.emit(*self._last)


class CloningPanel(QWidget):
    open_sequence = Signal(object)        # Sequence to open in a new tab

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self._seq_viewer = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        tabs = self._tabs = QTabWidget()
        from ui.additional_cloning import GatewayTab,TOPOTab
        from ui.lazy_workspaces import LazyTabPages
        self._enzyme_sites={}
        self._method_types=(GibsonTab,InFusionTab,RestrictionTab,TATab,GoldenGateTab,NEBuilderTab,GatewayTab,TOPOTab)
        self._method_titles=('Gibson Assembly','In-Fusion','Restriction / Insertion','TA / GC Cloning','Golden Gate','NEBuilder HiFi','Gateway','TOPO')
        self._methods=LazyTabPages(tabs,[(title,lambda index=i:self._create_method(index)) for i,title in enumerate(self._method_titles)],eager_first=False)
        method_row=QHBoxLayout();method_row.setContentsMargins(8,4,8,4);method_row.addWidget(QLabel('Cloning method:'))
        self._method_choice=QComboBox();self._method_choice.addItems([tabs.tabText(i) for i in range(tabs.count())]);self._method_choice.setMinimumContentsLength(24);method_row.addWidget(self._method_choice);method_row.addStretch();layout.addLayout(method_row)
        self._method_choice.currentIndexChanged.connect(self._choose_method);tabs.currentChanged.connect(self._sync_method);tabs.tabBar().hide()
        from ui.form_wheel_guard import protect_form_wheels
        protect_form_wheels(self._method_choice)
        layout.addWidget(tabs)
        callback=lambda s:self.refresh()
        core_engine.subscribe("sequence_loaded",callback)
        self.destroyed.connect(lambda *_:core_engine.unsubscribe("sequence_loaded",callback))

    def ensure_current(self):self._methods._ensure_current()

    def showEvent(self,event):
        super().showEvent(event)
        if hasattr(self,'_methods'):self.ensure_current()

    def _create_method(self,index):
        cls=self._method_types[index]
        tool=cls(core=self.core,parent=self) if cls is GoldenGateTab else cls(self.core,lambda:self._seq_viewer,parent=self)
        if cls is GoldenGateTab:tool._get_viewer=lambda:self._seq_viewer
        tool.product_ready.connect(self._show_product);self._refresh_method(tool)
        if tool._workflow.vector_map is not None:tool._workflow.previews[0].set_enzyme_sites(self._enzyme_sites)
        return tool

    def _refresh_method(self,tool):
        if hasattr(tool,'refresh'):tool.refresh()
        if hasattr(tool,'_insert'):tool._insert._fill_sources()

    @property
    def _gibson(self):return self._methods[0]
    @property
    def _in_fusion(self):return self._methods[1]
    @property
    def _re(self):return self._methods[2]
    @property
    def _ta(self):return self._methods[3]
    @property
    def _gg(self):return self._methods[4]
    @property
    def _nebuilder(self):return self._methods[5]
    @property
    def _gateway(self):return self._methods[6]
    @property
    def _topo(self):return self._methods[7]

    def _choose_method(self,index):
        if 0<=index<len(self._methods):self._methods.select(index)

    def _sync_method(self,*_):
        slot=self._methods.current_slot()
        if isinstance(slot,int):
            self._method_choice.blockSignals(True);self._method_choice.setCurrentIndex(slot);self._method_choice.blockSignals(False)

    def set_enzyme_sites(self,sites):
        self._enzyme_sites=sites
        for _,method in self._methods.created():
            workflow=method._workflow
            if workflow.vector_map is not None:workflow.previews[0].set_enzyme_sites(sites)

    def set_sequence_viewer(self, viewer):
        self._seq_viewer = viewer

    def refresh(self):
        for _,tool in self._methods.created():self._refresh_method(tool)

    def _show_product(self, product: Sequence, report: str):
        sender=self.sender()
        if sender and getattr(getattr(sender,"_workflow",None),"_opening_product",False):
            self.open_sequence.emit(product)
            return
        dlg = ProductViewerDialog(product, report, parent=QApplication.activeModalWidget() or self.window())
        dlg.open_requested.connect(self.open_sequence)
        dlg.exec()
