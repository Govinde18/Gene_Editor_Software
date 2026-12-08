"""Method-specific homology preparation and simulated intermediate review."""
from copy import deepcopy
from PySide6.QtCore import Qt,QObject,QEvent
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QFormLayout,QLabel,
    QComboBox,QCheckBox,QLineEdit,QDoubleSpinBox,QPushButton,QTableWidget,
    QTableWidgetItem,QHeaderView,QDialog,QFileDialog,QApplication,QToolButton,QMenu,QInputDialog,QListWidget,QDialogButtonBox,QAbstractItemView,QScrollArea,QGridLayout,QSizePolicy)
from core.sequence import Sequence
from core.primers import Primer
from core.cloning_annotations import transfer_segments,load_cloning_source
from cloning.gibson_simulation import GibsonComponent,simulate_gibson,link_gibson_history
import ui.theme as theme


class GibsonWorkspace(QObject):
    def __init__(self,owner,vector_box,parameters):
        super().__init__(owner)
        self.owner=owner;self.workflow=owner._workflow;self.vector=None;self.plan=None
        self.method_name=getattr(owner,"method_name","Gibson Assembly");self.supports_overlap_tm=self.method_name!="In-Fusion"
        self._overlay_cache={};self._vector_mapping=[]
        self.mode=QComboBox();self.mode.addItems(['Insert Fragment','Insert Multiple Fragments']+(['Assemble Multiple Fragments'] if self.method_name!='In-Fusion' else []))
        bar=QHBoxLayout();bar.addWidget(QLabel(self.method_name+':'));bar.addWidget(self.mode,1)
        self.circular=QCheckBox('Generate a circular product');self.circular.setChecked(True);bar.addWidget(self.circular)
        self.workflow.layout().insertLayout(0,bar)
        # Keep the familiar Product action; detailed design controls live in its
        # modal options instead of a second, competing long settings form.
        parameters.hide();owner._design_mode.setCurrentIndex(0);owner._design_mode.setEnabled(False)
        owner._choose_primers_button.setText('Choose Overlapping\nPCR Primers…')
        owner._choose_primers_button.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed)
        self.settings_summary=QLabel('Choose overlapping PCR primers, then review each prepared fragment and fusion boundary.')
        self.settings_summary.setWordWrap(True);parameters.parentWidget().layout().insertWidget(1,self.settings_summary)
        owner._overlap_tm=QDoubleSpinBox();owner._overlap_tm.setRange(20,80);owner._overlap_tm.setValue(48);owner._overlap_tm.setSuffix(' °C');owner._overlap_tm.setParent(parameters)
        owner._junction_tms=QLineEdit(parameters);owner._junction_tms.hide()
        from ui.cloning_panel import _SourceCombo
        source_type=_SourceCombo
        if self.method_name=='Gibson Assembly':
            from ui.gibson_fragment_controls import paint_choice
            class SourceChoice(_SourceCombo):
                def paintEvent(self,event):paint_choice(self,event)
            source_type=SourceChoice
        self.vector_sources=source_type(self._fill_vectors);self._fill_vectors();self.vector_sources.activated.connect(self._choose_vector)
        vector_box.layout().insertRow(0,'Source of vector:',self.vector_sources)
        self.vector_pcr_button=QPushButton('Amplify Vector with Primers…')
        self.vector_pcr_button.setToolTip('Choose saved primers or enter exact oligos, review PCR products, then use one as the opened vector. Existing primer tails are retained.')
        vector_box.layout().insertRow(1,self.vector_pcr_button)
        self.vector_pcr_button.clicked.connect(self.amplify_vector)
        self.vector_preparation=QComboBox()
        self.vector_preparation.addItems(['Use opened vector directly','Linearize by PCR'])
        self.vector_preparation.setCurrentIndex(owner._preparation.currentIndex())
        vector_box.layout().insertRow(2,'Vector preparation:',self.vector_preparation)
        self.vector_preparation.setToolTip('For the selected replacement region, design vector and insert PCR primers together under Product → Choose Overlapping PCR Primers.')
        self.vector_preparation.currentIndexChanged.connect(owner._preparation.setCurrentIndex)
        owner._preparation.currentIndexChanged.connect(self.vector_preparation.setCurrentIndex)
        self.vector_sources.setToolTip('The current document stays unchanged. Other vector sources are copied for this workflow.')
        self.vector_orientation=QComboBox();self.vector_orientation.addItems(['Forward','Reverse complement'])
        vector_box.layout().addRow('Orientation of vector:',self.vector_orientation)
        self.cut_choices=[QComboBox(),QComboBox()];self._cuts_key=None
        for i,combo in enumerate(self.cut_choices):
            vector_box.layout().addRow(f'Enzyme {i+1} cut:',combo);combo.currentIndexChanged.connect(self.invalidate)
        for combo in (owner._enz1,owner._enz2):
            combo.activated.connect(self._fill_cuts);combo.lineEdit().editingFinished.connect(self._fill_cuts)
        self.left_site=QComboBox();self.right_site=QComboBox()
        for control in (self.left_site,self.right_site):control.addItems(['Keep partial site','Regenerate complete site','Remove partial site'])
        vector_box.layout().addRow('Left vector / insert site:',self.left_site);vector_box.layout().addRow('Right insert / vector site:',self.right_site)
        self.site_note=QLabel('Site choices apply to restriction-enzyme opening. Restored bases are added to insert PCR tails.');self.site_note.setWordWrap(True);vector_box.layout().addRow(self.site_note)
        editor=owner._insert
        editor.setTitle('Source of fragment')
        fragment_preview=self.workflow.previews[1]
        fragment_preview.views.setCornerWidget(None,Qt.TopRightCorner)
        editor.layout().insertWidget(0,fragment_preview.detect_button);fragment_preview.detect_button.show()
        fragment_preview.detect_features_requested.connect(self.detect_fragment_features)
        editor.gibson_pcr=QCheckBox('Use as a template for PCR');editor.gibson_pcr.setChecked(True)
        editor.gibson_pcr.setToolTip('Clear to use the selected DNA directly; direct fragments must already have compatible terminal overlaps.')
        editor.layout().addWidget(editor.gibson_pcr)
        if self.method_name=='NEBuilder HiFi':
            editor.homology_strandedness=QComboBox();editor.homology_strandedness.addItem('Double-stranded DNA','double');editor.homology_strandedness.addItem('Single-stranded oligo','single')
            editor.homology_strandedness.setToolTip('An oligo includes both vector homology arms. Use a prepared opened vector and the oligo directly; no oligo PCR is invented.')
            strand_form=QFormLayout();strand_form.addRow('Fragment type:',editor.homology_strandedness);editor.layout().addLayout(strand_form)
            editor.homology_strandedness.currentIndexChanged.connect(self._strandedness_changed)
            editor.source_changed.connect(self._source_strandedness)
        editor.gibson_forward=QLineEdit();editor.gibson_reverse=QLineEdit()
        editor.gibson_forward.setPlaceholderText('Automatic forward primer name');editor.gibson_reverse.setPlaceholderText('Automatic reverse primer name')
        form=QFormLayout();form.addRow('Forward primer:',editor.gibson_forward);form.addRow('Reverse primer:',editor.gibson_reverse);editor.layout().addLayout(form)
        self.fragment_status=QLabel('PCR primers have not been chosen.');self.fragment_status.setWordWrap(True);editor.layout().addWidget(self.fragment_status)
        if self.method_name=='NEBuilder HiFi':
            self.copy_oligo_button=QPushButton('Copy Ordered Oligo');self.copy_oligo_button.setEnabled(False);self.copy_oligo_button.clicked.connect(self.copy_ordered_oligo);editor.layout().addWidget(self.copy_oligo_button)
        for field in (editor.gibson_forward,editor.gibson_reverse):field.textChanged.connect(self._names_changed)
        editor.gibson_pcr.toggled.connect(owner._inserts._store);editor.gibson_pcr.toggled.connect(self.invalidate)
        editor.homology_prefix=QLineEdit();editor.homology_suffix=QLineEdit()
        for field in (editor.homology_prefix,editor.homology_suffix):
            field.setMaxLength(120);field.setPlaceholderText("Optional added A/C/G/T bases; PCR preparation required")
            field.textChanged.connect(owner._inserts._store);field.textChanged.connect(self.invalidate)
        additions=QFormLayout();additions.addRow("Add at fragment 5′ end:",editor.homology_prefix);additions.addRow("Add at fragment 3′ end:",editor.homology_suffix);editor.layout().addLayout(additions)
        for c in (self.circular,):c.toggled.connect(self.invalidate)
        for c in (self.vector_orientation,self.left_site,self.right_site):c.currentIndexChanged.connect(self.invalidate)
        owner._overlap_tm.valueChanged.connect(self.invalidate);owner._junction_tms.textChanged.connect(self.invalidate)
        self.mode.currentIndexChanged.connect(self._mode_changed)
        collection=owner._inserts
        collection.list.hide()
        for i in range(collection.layout().itemAt(1).layout().count()):collection.layout().itemAt(1).layout().itemAt(i).widget().hide()
        toolbar=QHBoxLayout();self.fragment_choice=QComboBox();toolbar.addWidget(self.fragment_choice,1)
        self.fragment_choice.currentIndexChanged.connect(collection.list.setCurrentRow)
        collection.list.currentRowChanged.connect(self._sync_fragment_choice)
        for title,callback in (('−',collection.remove),('+',collection.add)):
            button=QPushButton(title);button.setFixedWidth(30);button.clicked.connect(callback);toolbar.addWidget(button)
        options=QToolButton();options.setText('Fragments');options.setPopupMode(QToolButton.InstantPopup)
        menu=QMenu(options);options.setMenu(menu);menu.addAction('Number of Fragments…',self.number_fragments);menu.addAction('Order of Fragments…',self.order_fragments);menu.addAction('Load Fragment Files…',self.load_files)
        toolbar.addWidget(options);collection.layout().insertLayout(0,toolbar)
        for surface in (collection,editor,editor.text,editor.text.viewport()):surface.setAcceptDrops(True);surface.installEventFilter(self)
        owner._inserts.structure_changed.connect(self._collection_changed)
        owner._inserts.selection_changed.connect(self._fragment_status)
        editor.name.textChanged.connect(self._collection_changed)
        owner._inserts.list.setMaximumHeight(85)
        self.prepared=QTableWidget(0,3);self.prepared.setHorizontalHeaderLabels(['Component','Preparation','Prepared size'])
        self.prepared.horizontalHeader().setTextElideMode(Qt.ElideRight);self.prepared.setHorizontalScrollMode(QTableWidget.ScrollPerPixel)
        for col in range(3):self.prepared.horizontalHeaderItem(col).setToolTip(self.prepared.horizontalHeaderItem(col).text())
        self.prepared.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch);self.prepared.setEditTriggers(QTableWidget.NoEditTriggers)
        for col in (1,2):self.prepared.horizontalHeader().setSectionResizeMode(col,QHeaderView.ResizeToContents)
        self.prepared.setSelectionBehavior(QTableWidget.SelectRows);self.prepared.setMaximumHeight(150);self.prepared.setMinimumHeight(90)
        self.prepared.cellDoubleClicked.connect(lambda row,column:self.inspect_prepared(row))
        self.inspect_button=QPushButton('Inspect Prepared DNA…');self.inspect_button.clicked.connect(lambda:self.inspect_prepared(self.prepared.currentRow()))
        self.inspect_button.setEnabled(False)
        from ui.gibson_diagram import GibsonAssemblyDiagram
        self.diagram=GibsonAssemblyDiagram();self.diagram.setAccessibleName(self.method_name+" preparation and assembly diagram");self.diagram.component_clicked.connect(self.inspect_prepared)
        diagram_scroll=QScrollArea();diagram_scroll.setFrameShape(QScrollArea.NoFrame);diagram_scroll.setWidgetResizable(True);diagram_scroll.setWidget(self.diagram);diagram_scroll.setFixedHeight(138)
        self.workflow.previews[-1].parentWidget().layout().insertWidget(1,diagram_scroll)
        self.open_primers=QPushButton('Copy All Primer Data');self.open_primers.clicked.connect(self.copy_primers);self.open_primers.setEnabled(False)
        product_layout=parameters.parentWidget().layout();product_layout.insertWidget(2,self.prepared)
        row=QVBoxLayout();row.addWidget(self.inspect_button);row.addWidget(self.open_primers);product_layout.insertLayout(3,row)
        for i in range(product_layout.count()):
            item=product_layout.itemAt(i);old=item.layout()
            if old is not None and any(old.itemAt(j).widget() is owner._primer_details for j in range(old.count())):
                while old.count():old.takeAt(0)
                product_layout.takeAt(i);grid=QVBoxLayout();grid.addWidget(owner._primer_details);grid.addWidget(owner._primer_export);grid.addWidget(owner._primer_add);product_layout.insertLayout(i,grid);break
        visual=self.workflow.previews[-1].parentWidget();visual.setMinimumWidth(240);visual.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Expanding)
        for combo in self.workflow.findChildren(QComboBox):
            combo.setMinimumContentsLength(8);combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon);combo.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed)
        from ui.form_wheel_guard import protect_form_wheels
        protect_form_wheels(self.workflow)
        self._collection_changed();self._site_state();owner._lin_mode.currentIndexChanged.connect(self._site_state)
        if self.method_name=='Gibson Assembly':
            from ui.gibson_fragment_controls import GibsonFragmentControls
            self.fragment_controls=GibsonFragmentControls(self)
            from ui.gibson_vector_controls import GibsonVectorControls
            self.vector_controls=GibsonVectorControls(self,vector_box)
            self.fragment_controls.stage_changed(self.workflow.tabs.currentIndex())

    def source(self):return self.vector if self.vector is not None else self.owner.core.sequence

    def use_vector_pcr_product(self,product,source_fingerprint):
        """Accept a reviewed literal PCR product without adding a second PCR."""
        from core.compatibility import content_fingerprint
        source=self.source()
        if source is None or content_fingerprint(source)!=source_fingerprint:
            raise ValueError('The vector source changed. Reopen vector PCR and review it again.')
        if not isinstance(product,Sequence) or not product.seq or product.is_circular or product.file_metadata.get('strandedness')=='single':
            raise ValueError('Choose a nonempty double-stranded linear PCR product.')
        self.vector=deepcopy(product)
        self._fill_vectors();self._cuts_key=None
        self.owner._lin_mode.setCurrentIndex(4)
        self.owner._preparation.setCurrentIndex(0)
        self.owner.refresh();self.invalidate();self.workflow.refresh_sources()
        self.workflow.status.setText(f'Vector PCR product selected: {len(product):,} bp. Existing primer tails retained; no second vector PCR is designed.')

    def amplify_vector(self):
        from core.engine import CoreEngine
        from core.compatibility import content_fingerprint
        from ui.pcr_window import PCRWindow
        source=self.source()
        if source is None:
            self.workflow.status.setText('Choose a vector source before selecting PCR primers.');return
        if self.mode.currentIndex()==2 or source.file_metadata.get('strandedness')=='single':
            self.workflow.status.setText('Vector PCR requires a double-stranded vector in an insertion workflow.');return
        fingerprint=content_fingerprint(source);core=CoreEngine();core.set_sequence(deepcopy(source))
        dialog=PCRWindow(core,parent=self.owner)
        dialog._workspace.create.setText('Use as Vector')
        dialog._workspace.close_after.hide()  # Vector handoff is a single reviewed selection.
        dialog.setWindowTitle('Gibson — Amplify Vector with Primers' if self.method_name=='Gibson Assembly' else self.method_name+' — Amplify Vector with Primers')
        for button in dialog.findChildren(QPushButton):
            if button.text()=='Open amplicon in new tab':button.setText('Use PCR Product as Vector')
        def selected(product):
            try:self.use_vector_pcr_product(product,fingerprint)
            except ValueError as error:self.workflow.status.setText(str(error))
        dialog.open_in_new_tab.connect(selected)
        try:dialog.exec()
        finally:dialog.deleteLater()

    def detect_fragment_features(self):
        from core.engine import CoreEngine
        from ui.feature_library_dialog import FeatureLibraryDialog
        e=self.owner._insert
        try:bases=e._raw_sequence()
        except ValueError as error:self.workflow.status.setText(str(error));return
        if not bases:self.workflow.status.setText('Choose fragment DNA before detecting its features.');return
        source=e._source_sequence if e._source_sequence is not None and e._source_sequence.seq==bases else Sequence(name=e.name.text(),seq=bases,topology='linear')
        core=CoreEngine();core.set_sequence(source.clone());before=core.sequence.to_dict()
        dialog=FeatureLibraryDialog(core,parent=self.owner,auto_detect=True);dialog.position_requested.connect(self.workflow.fragment_map.flash)
        try:dialog.exec()
        finally:dialog.cleanup();dialog.deleteLater()
        if core.sequence.to_dict()!=before:
            e._source_sequence=core.sequence;e.source_changed.emit();self.workflow.refresh_sources()

    def _fill_vectors(self):
        if not hasattr(self,'vector_sources'):return
        control=self.vector_sources;blocked=control.blockSignals(True);control.clear()
        current=self.owner.core.sequence
        control.addItem(current.name if self.method_name=='Gibson Assembly' and current is not None else 'Current document',None);control.addItem('Browse…','browse')
        if self.vector is not None:control.addItem(self.vector.name,self.vector);control.setCurrentIndex(2)
        from pathlib import Path
        recent=[]
        for window in QApplication.topLevelWidgets():
            if hasattr(window,'_tabs') and hasattr(window,'current_tab'):
                for i in range(window._tabs.count()):
                    source=getattr(getattr(window._tabs.widget(i),'core',None),'sequence',None)
                    if isinstance(source,Sequence):control.addItem('Open: '+source.name,source)
                if callable(getattr(window,'_recent',None)):recent.extend(window._recent())
        for path in dict.fromkeys(recent):control.addItem('Recent: '+Path(path).name,path)
        control.blockSignals(blocked)

    def _choose_vector(self,index):
        value=self.vector_sources.itemData(index)
        if value is None:self.vector=None
        elif isinstance(value,Sequence):self.vector=value.clone()
        else:
            path=value
            if value=='browse':path,_=QFileDialog.getOpenFileName(self.owner,'Source of vector','','DNA files (*.dna *.gb *.gbk *.fasta *.fa *.gge);;All files (*)')
            if not path:return
            try:self.vector=load_cloning_source(path)
            except (OSError,ValueError) as error:self.workflow.status.setText(str(error));return
        self._fill_vectors()
        self._fill_cuts()
        source=self.source()
        if source is not None:
            self.owner._vec_info.setText(f'{source.name} · {len(source):,} bp · {source.topology}')
            for spin in (self.owner._lin_pos,self.owner._replace_start,self.owner._replace_end):spin.setMaximum(max(1,len(source)))
        self.invalidate()

    def _site_state(self,*_):
        enabled=self.owner._lin_mode.currentIndex() in (1,2)
        for c in (self.left_site,self.right_site):c.setEnabled(enabled)
        for i,c in enumerate(self.cut_choices):c.setEnabled(enabled and (i==0 or self.owner._lin_mode.currentIndex()==1))
        self._fill_cuts()

    def _fill_cuts(self,*_):
        source=self.source()
        if source is None:return
        from ui.cloning_panel import _enzyme_name
        from restriction.digest import find_sites
        from core.compatibility import content_fingerprint
        names=[_enzyme_name(self.owner._enz1),_enzyme_name(self.owner._enz2)]
        key=(content_fingerprint(source),*names)
        if key==self._cuts_key:return
        self._cuts_key=key
        for combo,name in zip(self.cut_choices,names):
            previous=combo.currentData();blocked=combo.blockSignals(True);combo.clear();combo.addItem('Choose a cut site…',None)
            sites=find_sites(source.seq,name,source.is_circular,source.chemistry) if name else []
            for site in sites:combo.addItem(f'{name} · before base {site.cut_top+1:,}',site.cut_top)
            match=combo.findData(previous)
            combo.setCurrentIndex(1 if len(sites)==1 else max(0,match));combo.blockSignals(blocked)

    def _mode_changed(self,*_):
        if self.mode.currentIndex()==0 and self.owner._inserts.list.count()>1:
            self.mode.setCurrentIndex(1);self.workflow.status.setText('Existing fragments retained. Remove extra fragments to return to the single-insert workflow.');return
        free=self.mode.currentIndex()==2
        self.workflow.tabs.setTabVisible(0,not free);self.circular.setEnabled(free)
        if not free:self.circular.setChecked(True)
        if self.mode.currentIndex()==1 and self.owner._inserts.list.count()==1:self.owner._inserts.add()
        if free and self.workflow.tabs.currentIndex()==0:self.workflow.tabs.setCurrentIndex(1)
        self._collection_changed();self.invalidate()

    def set_mode(self,index):self.mode.setCurrentIndex(index);self._mode_changed()

    def _collection_changed(self,*_):
        count=self.owner._inserts.list.count()
        if count>1 and self.mode.currentIndex()==0:self.mode.setCurrentIndex(1)
        self.workflow.tabs.setTabText(1,'Fragment' if count==1 else f'Fragments ({count})')
        if hasattr(self,'fragment_choice'):
            self.fragment_choice.blockSignals(True);self.fragment_choice.clear()
            for i in range(count):self.fragment_choice.addItem(f'Fragment {i+1}: '+self.owner._inserts.list.item(i).data(Qt.UserRole).get('name',''))
            self.fragment_choice.setCurrentIndex(self.owner._inserts.list.currentRow());self.fragment_choice.blockSignals(False)
        self._fragment_status()

    def _sync_fragment_choice(self,row):
        blocked=self.fragment_choice.blockSignals(True);self.fragment_choice.setCurrentIndex(row);self.fragment_choice.blockSignals(blocked)

    def number_fragments(self):
        collection=self.owner._inserts
        n,ok=QInputDialog.getInt(self.owner,'Number of Fragments','Fragments (1–10):',collection.list.count(),1,10)
        if not ok:return
        while collection.list.count()<n:collection.add()
        while collection.list.count()>n:collection.list.setCurrentRow(collection.list.count()-1);collection.remove()

    def order_fragments(self):
        collection=self.owner._inserts;collection._store();dialog=QDialog(self.owner);dialog.setWindowTitle('Order of Fragments');dialog.resize(450,330)
        layout=QVBoxLayout(dialog);records=QListWidget();records.setSelectionMode(QAbstractItemView.ExtendedSelection);layout.addWidget(records)
        for i in range(collection.list.count()):records.addItem(collection.list.item(i).text());records.item(i).setData(Qt.UserRole,i)
        def move(step):
            selected=sorted((records.row(item) for item in records.selectedItems()),reverse=step>0)
            if not selected or min(selected)+step<0 or max(selected)+step>=records.count():return
            for row in selected:
                item=records.takeItem(row);records.insertItem(row+step,item);item.setSelected(True)
        row=QHBoxLayout();layout.addLayout(row)
        for title,step in (('Move Up',-1),('Move Down',1)):
            button=QPushButton(title);button.clicked.connect(lambda checked=False,step=step:move(step));row.addWidget(button)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);layout.addWidget(buttons);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject)
        try:
            if dialog.exec()!=QDialog.Accepted:return
            selected=collection.list.currentRow();order=[records.item(i).data(Qt.UserRole) for i in range(records.count())]
            collection._loading=True;collection.list.blockSignals(True)
            items=[collection.list.takeItem(0) for _ in range(collection.list.count())]
            for i in order:collection.list.addItem(items[i])
            collection.list.blockSignals(False);collection._loading=False;collection.list.setCurrentRow(order.index(selected));collection._load(collection.list.currentRow());collection.structure_changed.emit()
        finally:dialog.deleteLater()

    def eventFilter(self,surface,event):
        if event.type() in (QEvent.DragEnter,QEvent.DragMove) and event.mimeData().hasUrls():event.acceptProposedAction();return True
        if event.type()==QEvent.Drop and event.mimeData().hasUrls():
            self.load_paths([u.toLocalFile() for u in event.mimeData().urls()]);event.acceptProposedAction();return True
        return super().eventFilter(surface,event)

    def load_files(self):
        paths,_=QFileDialog.getOpenFileNames(self.owner,'Source of fragments','','DNA files (*.dna *.gb *.gbk *.fasta *.fa *.gge);;All files (*)')
        self.load_paths(paths)

    def load_paths(self,paths):
        if not paths:return
        collection=self.owner._inserts
        try:
            sources=[load_cloning_source(path) for path in paths]
            blank=not self.owner._insert.text.toPlainText().strip()
            if collection.list.count()+len(sources)-int(blank)>10:raise ValueError('This workflow supports at most ten insert fragments. No files were loaded.')
            for i,source in enumerate(sources):
                if i or not blank:collection.add()
                e=self.owner._insert;e.name.setText(source.name);e.text.setPlainText(source.seq);e._source_sequence=source.clone();e.source_changed.emit()
            self._collection_changed()
        except (ValueError,OSError) as error:self.workflow.status.setText(str(error))

    def boundary_count(self):
        count=self.owner._inserts.list.count()+(self.mode.currentIndex()!=2)
        return count if self.circular.isChecked() else count-1

    def invalidate(self,*_):
        self.plan=None;self.prepared.setRowCount(0);self.inspect_button.setEnabled(False);self.open_primers.setEnabled(False)
        self.workflow.invalidate();self._fragment_status()

    def _fragment_status(self,*_):
        e=self.owner._insert
        single=hasattr(e,'homology_strandedness') and e.homology_strandedness.currentData()=='single'
        e.gibson_pcr.setEnabled(not single)
        if single and e.gibson_pcr.isChecked():
            blocked=e.gibson_pcr.blockSignals(True);e.gibson_pcr.setChecked(False);e.gibson_pcr.blockSignals(blocked);self.owner._inserts._store()
        if hasattr(self,'copy_oligo_button'):self.copy_oligo_button.setEnabled(single and self.plan is not None)
        e.gibson_forward.setEnabled(e.gibson_pcr.isChecked());e.gibson_reverse.setEnabled(e.gibson_pcr.isChecked())
        self.fragment_status.setText('Use directly: compatible terminal homology will be checked.' if not e.gibson_pcr.isChecked() else 'PCR primers have not been chosen.' if self.plan is None else 'PCR preparation simulated. Review the primers and prepared DNA in Product.')
        if single:self.fragment_status.setText('Use directly as a 31–200 nt oligo with two terminal homology arms and a nonempty insert. Prepare the linear vector separately. Orientation changes assembly placement; Copy Ordered Oligo retains the original 5′→3′ strand.')
        if self.plan is not None and e.gibson_pcr.isChecked():
            index=self.owner._inserts.list.currentRow()+(self.mode.currentIndex()!=2)
            start=2*sum(c.pcr for c in self.plan.components[:index])
            for field,p in zip((e.gibson_forward,e.gibson_reverse),self.plan.primers[start:start+2]):
                if not field.text():
                    blocked=field.blockSignals(True);field.setText(p.name);field.blockSignals(blocked)
            self.owner._inserts._store()
            if hasattr(self,'fragment_controls'):
                self.fragment_controls.show_designed(self.plan.primers[start:start+2])

    def _strandedness_changed(self,*_):
        if self.owner._inserts._loading:return
        self._fragment_status();self.owner._inserts._store();self.invalidate()

    def _source_strandedness(self):
        editor=self.owner._insert;source=editor._source_sequence
        editor.homology_strandedness.setCurrentIndex(1 if source is not None and source.file_metadata.get('strandedness')=='single' else 0)
        self._fragment_status();self.owner._inserts._store();self.invalidate()

    def copy_ordered_oligo(self):
        if self.plan is None or not self.workflow._current_preview():return
        index=self.owner._inserts.list.currentRow()+(self.mode.currentIndex()!=2)
        component=self.plan.components[index]
        if component.strandedness=='single':QApplication.clipboard().setText(component.ordered_sequence)

    def source_overlay(self,model,vector=False):
        """Planned primer sites on original source coordinates; never saved back."""
        if vector and hasattr(self,'vector_controls'):
            self.vector_controls.sync_source()
            if model is not None and self.vector_controls.active():
                from core.cloning_pcr import prepare_cloning_pcr
                try:
                    product,_=prepare_cloning_pcr(model,self.vector_controls.manual)
                    if product is not None:
                        overlay=model.clone();overlay._gge_preview_origin=getattr(model,'_gge_preview_origin',model)
                        evidence=product.file_metadata['pcr_review'];chosen={(evidence[key]['name'],evidence[key]['sequence']) for key in ('forward','reverse')}
                        overlay._gge_vector_pcr=evidence
                        overlay.primers=[p for p in overlay.primers if (p.name,p.sequence) not in chosen]
                        for key in ('forward','reverse'):overlay.primers.append(Primer.from_dict(evidence[key]))
                        return overlay
                except ValueError:pass
                return model
        if not vector and model is not None and hasattr(self,'fragment_controls'):
            data=self.fragment_controls.data();values=data.get('gibson_manual_primers') or {}
            if data.get('gibson_pcr',True) and any(values.get('sequences',[])):
                from core.cloning_pcr import prepare_cloning_pcr
                try:
                    product,results=prepare_cloning_pcr(model,values)
                    if product is not None:
                        overlay=model.clone();overlay._gge_preview_origin=getattr(model,'_gge_preview_origin',model)
                        evidence=product.file_metadata['pcr_review']
                        chosen={(evidence[key]['name'],evidence[key]['sequence']) for key in ('forward','reverse')}
                        overlay.primers=[p for p in overlay.primers if (p.name,p.sequence) not in chosen]
                        for key in ('forward','reverse'):overlay.primers.append(Primer.from_dict(evidence[key]))
                        return overlay
                except ValueError:pass
                return model
        if self.plan is None or model is None:return model
        if vector:
            if self.mode.currentIndex()==2:return model
            index=0;mapping=self._vector_mapping
        else:
            index=self.owner._inserts.list.currentRow()+(self.mode.currentIndex()!=2)
            from core.cloning_regions import region_mapping
            e=self.owner._insert
            mapping=region_mapping(len(model),e.start.value(),e.end.value(),model.is_circular,bool(e.orientation.currentIndex()))
        if not self.plan.components[index].pcr:return model
        first=2*sum(c.pcr for c in self.plan.components[:index]);pair=self.plan.primers[first:first+2]
        from core.compatibility import content_fingerprint
        key=(id(self.plan),index,content_fingerprint(model),tuple((p.name,p.sequence) for p in pair))
        cached=self._overlay_cache.get(vector)
        if cached is not None and cached[0]==key:return cached[1]
        overlay=model.clone();overlay._gge_preview_origin=getattr(model,'_gge_preview_origin',model);prepared=self.plan.components[index].source
        def original(position):
            for a,b,destination,direction in mapping:
                if destination<=position<destination+b-a:
                    return (a+position-destination if direction==1 else b-1-position+destination),direction
            raise ValueError('Planned primer position is outside the selected source region.')
        for p,strand in zip(pair,(1,-1)):
            length=len(p.annealing_region);a=0 if strand==1 else len(prepared)-length;b=a+length
            lo,direction=original(a);hi,other=original(b-1)
            if direction!=other:raise ValueError('Planned primer spans incompatible source orientations.')
            start=lo if direction==1 else hi
            overlay.primers.append(Primer(name=p.name,sequence=p.sequence,start=start,end=start+length,strand=strand*direction,tm=p.tm_annealing,description=f'Planned {self.method_name} PCR primer overlay; original source document is unchanged.'))
        self._overlay_cache[vector]=(key,overlay)
        return overlay

    def _names_changed(self,*_):
        if self.owner._inserts._loading:return
        self.owner._inserts._store()
        # Names are presentation choices, independent of DNA, end preparation
        # and overlap calculations. Existing Product name edits use the same path.
        if self.plan is None or self.workflow._product is None:return
        index=self.owner._inserts.list.currentRow()+(self.mode.currentIndex()!=2)
        component=self.plan.components[index]
        if not component.pcr:return
        # Duplicate template names cannot identify the component; derive its
        # primer offset from the explicit preparation order instead.
        start=2*sum(c.pcr for c in self.plan.components[:index]);e=self.owner._insert
        for row,value in ((start,e.gibson_forward.text()),(start+1,e.gibson_reverse.text())):
            if value.strip():self.owner._primers.item(row,0).setText(value.strip())

    def _vector(self):
        o=self.owner;s=self.source()
        if s is None:raise ValueError('Choose a vector source.')
        if s.file_metadata.get('strandedness')=='single':raise ValueError('Use a double-stranded vector. Single-stranded input is supported only as an NEBuilder oligo insert.')
        if hasattr(self,'vector_controls') and self.vector_controls.active():
            backbone=self.vector_controls.prepared()
            self._vector_counts=dict(features=len(backbone.features),primers=len(backbone.primers),omitted=0,translation_review=0)
            self._vector_mapping=[];self._vector_selection='Primer-defined vector PCR; '+self.vector_orientation.currentText()
            return backbone,0,'','',list(backbone.file_metadata.get('pcr_review',{}).get('feature_warnings',[]))
        mode=o._lin_mode.currentIndex();left_add=right_add=''
        if mode==4:
            if s.is_circular:raise ValueError('Use a linear document for a directly prepared linear vector.')
            a=b=len(s)
        elif mode==3:
            a,b=o._replace_start.value()-1,o._replace_end.value()
            if not 0<=a<b<=len(s):raise ValueError('Choose a valid vector replacement range.')
        elif mode==0:a=b=o._lin_pos.value()-1
        else:
            self._fill_cuts()
            from ui.cloning_panel import _enzyme_name
            from restriction.digest import find_sites
            names=[_enzyme_name(o._enz1)]+([_enzyme_name(o._enz2)] if mode==1 else [])
            sites=[]
            for i,name in enumerate(names):
                found=find_sites(s.seq,name,s.is_circular,s.chemistry) if name else []
                if not found:raise ValueError(f'{name or "Selected enzyme"} has no usable cuts.')
                selected=self.cut_choices[i].currentData()
                chosen=next((site for site in found if site.cut_top==selected),None)
                if chosen is None:raise ValueError(f'{name} has {len(found)} usable cuts. Choose the exact enzyme cut in Vector.')
                sites.append(chosen)
            sites.sort(key=lambda site:site.cut_top);ls,rs=sites[0],sites[-1];a,b=ls.cut_top,rs.cut_top
            for site in sites:
                if not 0<=site.position<=site.cut_top<=site.position+len(site.recognition)<=len(s):
                    raise ValueError('This site crosses the origin or cuts outside its recognition sequence. Use an explicitly prepared linear vector for this geometry.')
            if self.left_site.currentIndex()==1:left_add=s.seq[a:ls.position+len(ls.recognition)]
            elif self.left_site.currentIndex()==2:a=ls.position
            if self.right_site.currentIndex()==1:right_add=s.seq[rs.position:b]
            elif self.right_site.currentIndex()==2:b=rs.position+len(rs.recognition)
        if not 0<=a<=b<=len(s):raise ValueError('Invalid vector opening.')
        if not s.is_circular and mode!=4:raise ValueError('Choose full-length prepared linear vector, or a circular vector source.')
        backbone=Sequence(name=s.name,seq=s.seq[b:]+s.seq[:a],topology='linear');segments=[]
        if b<len(s):segments.append((b,len(s),0,1))
        if a:segments.append((0,a,len(s)-b,1))
        issues=[];self._vector_counts=transfer_segments(s,backbone,segments,issues=issues,report_outside=True)
        if mode in (1,2):issues.append('Restriction preparation is represented by declared top-strand boundaries. End resection/polishing kinetics and reaction yield are not predicted; review restored/removed site bases in Product Sequence.')
        origin=len(s)-b if b else len(backbone)
        if self.vector_orientation.currentIndex():
            from core.sequence_orientation import orient_sequence
            from cloning.gibson import _rc
            backbone=orient_sequence(backbone,'reverse_complement');left_add,right_add=_rc(right_add),_rc(left_add)
            origin=0
            segments=[(lo,hi,len(backbone)-(destination+hi-lo),-1) for lo,hi,destination,direction in segments]
        self._vector_mapping=segments
        region='full prepared linear vector' if mode==4 else f'insertion before base {a+1}' if a==b else f'replace bases {a+1}–{b}'
        self._vector_selection=region+'; '+self.vector_orientation.currentText()+'; '+self.left_site.currentText()+' / '+self.right_site.currentText()
        return backbone,origin,left_add,right_add,issues

    def simulate(self):
        o=self.owner;self.plan=None;o._last=None;o._designed=[];o._planned_primers=[];o._primer_contexts=[];o._primers.setRowCount(0)
        try:
            components=[];origin=0;warnings=[];prefix=suffix='';donor_omitted=0
            if self.mode.currentIndex()!=2:
                backbone,origin,prefix,suffix,warnings=self._vector()
                manual_vector=hasattr(self,'vector_controls') and self.vector_controls.active()
                components.append(GibsonComponent(backbone,o._preparation.currentIndex()==1 and not manual_vector,vector=True,parent_source=self.source().clone(),selection=self._vector_selection))
            for i,(source,counts,issues) in enumerate(o._inserts.prepared_sources()):
                data=o._inserts.list.item(i).data(Qt.UserRole)
                pcr=data.get('gibson_pcr',True)
                manual=data.get('gibson_manual_primers') or {}
                if pcr and any(manual.get('sequences',[])):
                    from core.cloning_pcr import prepare_cloning_pcr
                    template=data.get('source')
                    if template is None:
                        from core.sequence import clean_sequence
                        text=data['raw'].strip()
                        if text.startswith('>'):
                            from core.file_io.fasta_parser import parse_fasta_text
                            template=parse_fasta_text(text)
                        else:template=Sequence(name=data['name'],seq=clean_sequence(text),topology='linear')
                    source,alternatives=prepare_cloning_pcr(template,manual)
                    if source is None:raise ValueError(f'Fragment {i+1}: choose one of the {len(alternatives)} amplified products.')
                    if data['orientation']:
                        from core.sequence_orientation import orient_sequence
                        source=orient_sequence(source,'reverse_complement')
                    pcr=False  # Literal oligos already contain their tails.
                    issues=list(source.file_metadata.get('pcr_review',{}).get('feature_warnings',[]))
                    counts=dict(counts,omitted=0)
                    if data.get('added_prefix') or data.get('added_suffix'):
                        raise ValueError('Custom PCR primers specify the complete ordered oligos. Clear separately added fragment bases before using them.')
                components.append(GibsonComponent(source,pcr,data.get('forward_name',''),data.get('reverse_name',''),added_prefix=data.get('added_prefix',''),added_suffix=data.get('added_suffix','')))
                if data.get('strandedness')=='single':
                    from core.primers import reverse_complement
                    components[-1].strandedness='single';components[-1].strand=-1 if data['orientation'] else 1
                    components[-1].ordered_sequence=reverse_complement(source.seq) if data['orientation'] else source.seq
                raw=data.get('source')
                if raw is None:
                    from core.sequence import clean_sequence
                    text=data['raw'].strip()
                    if text.startswith('>'):
                        from core.file_io.fasta_parser import parse_fasta_text
                        raw=parse_fasta_text(text)
                    else:raw=Sequence(name=data['name'],seq=clean_sequence(text),topology='linear')
                components[-1].parent_source=raw.clone();components[-1].selection=f'{data["start"]}–{data["end"]}; '+('reverse complement' if data['orientation'] else 'forward')
                warnings.extend(issues)
                donor_omitted+=counts['omitted']
            if prefix:components[1].added_prefix=prefix+components[1].added_prefix
            if suffix:components[-1].added_suffix+=suffix
            raw=o._junction_lengths.text().strip();lengths=[int(x.strip()) for x in raw.split(',')] if raw else None
            raw=o._junction_tms.text().strip();temperatures=[float(x.strip()) for x in raw.split(',')] if raw else None
            plan=simulate_gibson(components,circular=self.circular.isChecked(),overlap=o._overlap.value(),overlap_tm=o._overlap_tm.value() if self.supports_overlap_tm else None,junction_lengths=lengths,junction_tms=temperatures if self.supports_overlap_tm else None,target_tm=o._tm.value(),min_anneal=o._min_anneal.value(),max_anneal=o._max_anneal.value(),split=o._allocation.currentIndex()==1,origin=origin,method_name=self.method_name)
            plan.annotation_counts['donor']['omitted']+=donor_omitted
            if self.mode.currentIndex()!=2:plan.annotation_counts['vector']['omitted']+=self._vector_counts['omitted']
            plan.warnings.extend(warnings);plan.product.name=(self.source().name if self.mode.currentIndex()!=2 and self.source() else 'Fragments')+('_Gibson' if self.method_name=='Gibson Assembly' else '_'+self.method_name.replace(' ','_'))
            self.plan=plan;o._plan=plan;o._planned_primers=list(plan.primers);o._primer_contexts=plan.primer_contexts
            self.diagram.set_plan(plan)
            for p in plan.primers:
                row=o._primers.rowCount();o._primers.insertRow(row)
                for col,value in enumerate((p.name,p.sequence,str(p.length),f'{p.tm_annealing:.1f}',f'{p.tm_full:.1f}')):
                    item=QTableWidgetItem(value);item.setToolTip(value)
                    if col:item.setFlags(item.flags()&~Qt.ItemIsEditable)
                    if col==1:item.setData(Qt.UserRole,{'tail_length':len(p.overlap_region)})
                    o._primers.setItem(row,col,item)
                o._designed.append(Primer(name=p.name,sequence=p.sequence,description=f'{self.method_name} PCR primer; {len(p.overlap_region)} nt added tail; template {plan.primer_contexts[row][0]}'))
            # Designed oligos are available on the assembled construct, with
            # their own actual product hybridization coordinates when locatable.
            plan.product_primers=[]
            for p in o._designed:
                p=deepcopy(p);p.locate(plan.product.seq,plan.product.is_circular);plan.product.primers.append(p);plan.product_primers.append(p)
            self.prepared.setRowCount(len(components))
            for i,(c,step) in enumerate(zip(components,plan.preparation_steps)):
                unit='nt' if c.strandedness=='single' else 'bp'
                for col,value in enumerate((c.source.name,step['kind'],f'{len(step["sequence"]):,} {unit}')):
                    item=QTableWidgetItem(value);item.setToolTip(value);self.prepared.setItem(i,col,item)
            report=plan.report();plan.product.comments=report;o._last=(plan.product,report);o._result.setPlainText(report)
            o._primer_add.setEnabled(bool(plan.primers));o._primer_export.setEnabled(bool(plan.primers));o._primer_details.setEnabled(bool(plan.primers))
            single=any(c.strandedness=='single' for c in plan.components)
            for control in (o._primers,o._primer_add,o._primer_export,o._primer_details):control.setVisible(bool(plan.primers))
            o._choose_primers_button.setText('Choose Overlapping\nPCR Primers…' if plan.primers else 'Assembly Options…')
            self.open_primers.setText('Copy Ordered Oligo' if single else 'Copy All Primer Data')
            self.inspect_button.setEnabled(True);self.open_primers.setEnabled(bool(plan.primers) or single);self.settings_summary.setText(f'{len(components)} prepared components · {len(plan.junctions)} verified overlaps · {len(plan.primers)} PCR primers')
            self._fragment_status()
            if hasattr(self,'vector_controls') and components[0].vector and components[0].pcr:self.vector_controls.show_designed(plan.primers[:2])
            o._show_product()
        except (ValueError,IndexError) as error:
            self.prepared.setRowCount(0);self.inspect_button.setEnabled(False);self.open_primers.setEnabled(False);o._result.setPlainText(str(error))

    def inspect_prepared(self,row):
        if self.plan is None or not self.workflow._current_preview():return
        row=0 if row<0 else row
        if row>=len(self.plan.components):return
        step=self.plan.preparation_steps[row];component=self.plan.components[row]
        dialog=QDialog(self.owner);dialog.setWindowTitle(step['kind']+' — '+component.source.name);dialog.resize(950,650)
        layout=QVBoxLayout(dialog);label=QLabel('Simulated prepared DNA. PCR tails are included; this is the actual input checked at assembly junctions.');label.setWordWrap(True);layout.addWidget(label)
        from ui.cloning_preview import CloningPreview
        view=CloningPreview(coordinate_input=False);layout.addWidget(view,1)
        from cloning.gibson_simulation import prepared_document
        model=prepared_document(self.plan,row)
        view.map.set_sequence(model);view.sync_source()
        if component.strandedness=='single':
            label.setText('Actual ordered 5′→3′ single-stranded oligo. The assembly orientation is '+str(component.strand)+'. Both homology arms are included.')
            view.views.setCurrentIndex(1);view.viewer._act_comp.setChecked(False)
        close=QPushButton('Close');close.clicked.connect(dialog.reject);layout.addWidget(close)
        try:dialog.exec()
        finally:dialog.deleteLater()

    def copy_primers(self):
        if self.plan is None or not self.workflow._current_preview():return
        if any(c.strandedness=='single' for c in self.plan.components):self.copy_ordered_oligo();return
        QApplication.clipboard().setText('Name\tSequence (5′→3′)\tLength\tAnnealing Tm (°C)\n'+'\n'.join(f'{p.name}\t{p.sequence}\t{p.length}\t{p.tm_annealing:.1f}' for p in self.plan.primers))

    def link_history(self,product):return link_gibson_history(self.plan,product)
