"""Vector/fragment entry modes for sequence-preserving Golden Gate PCR design."""
from PySide6.QtCore import QObject
from PySide6.QtWidgets import QLabel,QComboBox,QHBoxLayout,QFormLayout,QGroupBox
from core.sequence import Sequence
from core.cloning_annotations import transfer_segments


class GoldenGateVectorWorkspace(QObject):
    def __init__(self,owner):
        super().__init__(owner);self.owner=owner;self.workflow=owner._workflow;self._oriented_key=None;self._oriented_source=None;self._orientation_error='';self._digest_key=None;self.direct_digest=None;self._auto_key=None
        from ui.cloning_panel import _SeqInput
        self.mode=QComboBox();self.mode.addItems(['Insert Fragment','Insert Multiple Fragments','Assemble Multiple Fragments'])
        self.mode.setCurrentIndex(2);row=QHBoxLayout();row.addWidget(QLabel('Golden Gate Assembly:'));row.addWidget(self.mode,1)
        self.workflow.layout().insertLayout(0,row)
        self.input=_SeqInput('Vector source — copied DNA and annotations',owner.core,getattr(owner,'_get_viewer',lambda:None))
        self.input.name.setText('Vector')
        params=QGroupBox('Vector preparation');form=QFormLayout(params)
        self.preparation=QComboBox();self.preparation.addItems(['Run PCR and digest','Digest existing Type IIS sites']);form.addRow('Prepare vector:',self.preparation)
        self.opening=QComboBox();self.opening.addItems(['Insert before selected start base','Replace selected region','Use full prepared linear backbone'])
        form.addRow('Retain backbone:',self.opening)
        note=QLabel('Use existing compatible Type IIS sites to digest the vector directly, or amplify the selected retained backbone by PCR. All products and fusion overhangs must be reviewed before assembly.')
        note.setWordWrap(True);form.addRow(note)
        self.canvas=self.workflow._page('Vector',[self.input,params]);self.preview=self.workflow.previews.pop();self.workflow.previews.insert(0,self.preview)
        self.workflow._maps.remove(self.canvas);self.workflow._maps.insert(0,self.canvas)
        self.workflow.tabs.tabBar().moveTab(self.workflow.tabs.count()-1,0)
        self.workflow.vector_map=self.canvas
        self.preview.detect_button.show();self.preview.detect_features_requested.connect(lambda:owner._detect_gg_features(vector=True))
        self.preview.coordinate_input=True;self.preview._hint='Select vector DNA to replace, or click a position for insertion.';self.preview.notice.setText(self.preview._hint)
        self.canvas.region_selected.connect(self.select_region);self.canvas.position_clicked.connect(self.select_position)
        self.canvas.feature_clicked.connect(self.select_feature)
        self.input.source_changed.connect(self.changed);self.input.text.textChanged.connect(self.changed);self.input.name.textChanged.connect(self.changed)
        self.input.start.valueChanged.connect(self.changed);self.input.end.valueChanged.connect(self.changed);self.input.orientation.currentIndexChanged.connect(self.changed)
        self.opening.currentIndexChanged.connect(self.changed);self.preparation.currentIndexChanged.connect(self.changed);self.mode.currentIndexChanged.connect(self._mode_changed)
        owner._table.model().rowsInserted.connect(self._update_fragment_title);owner._table.model().rowsRemoved.connect(self._update_fragment_title)
        self.input.source_changed.connect(self._automatic_preparation);owner._enzyme_combo.currentTextChanged.connect(self._automatic_preparation)
        from PySide6.QtWidgets import QPushButton
        for button in self.input.findChildren(QPushButton):
            if button.text()=="Use selection":
                button.clicked.disconnect();button.clicked.connect(self.use_main_selection);button.setEnabled(hasattr(owner,"_get_viewer"))
        if owner.core is not None and owner.core.sequence is not None:
            source=owner.core.sequence;self.input.name.setText(source.name);self.input.text.setPlainText(source.seq);self.input._source_sequence=source.clone();self.input.source_changed.emit()
        self._automatic_preparation();self._mode_changed()
        from ui.form_wheel_guard import protect_form_wheels
        protect_form_wheels(self.workflow)

    def set_mode(self,index):
        self.mode.setCurrentIndex(index);self._mode_changed()
        if self.owner._table.rowCount()==0:
            for _ in range(1 if index==0 else 2):self.owner._add_row()
        if index!=2:self.workflow.tabs.setCurrentIndex(0)

    def active(self):return self.mode.currentIndex()!=2

    def _mode_changed(self,*_):
        self._update_fragment_title()
        self.workflow.tabs.setTabVisible(0,self.active())
        if self.active():self.owner._input_mode.setCurrentIndex(2);self.owner._circular.setChecked(True)
        if hasattr(self.owner,'golden'):self.changed()

    def _update_fragment_title(self,*_):
        count=self.owner._table.rowCount()
        self.workflow.tabs.setTabText(1,'Fragment' if count<=1 else f'Fragments ({count})')

    def source(self):
        dna=self.input._raw_sequence();source=self.input._source_sequence
        if not dna:return None
        if source is not None and source.seq==dna:
            if source.name!=self.input.name.text():source=source.clone();source.name=self.input.name.text()
        else:source=Sequence(name=self.input.name.text() or 'Vector',seq=dna,topology='circular')
        if self.input.orientation.currentIndex():
            from core.compatibility import content_fingerprint
            from core.sequence_orientation import orient_sequence
            key=content_fingerprint(source)
            if key!=self._oriented_key:
                try:self._oriented_source=orient_sequence(source,'reverse_complement');self._orientation_error=''
                except ValueError as error:self._oriented_source=None;self._orientation_error=str(error)
                self._oriented_key=key
            return self._oriented_source if self._oriented_source is not None else source
        self._orientation_error=''
        return source

    def changed(self,*_):
        self.workflow.invalidate();self.refresh();self._update_controls()
        if self._orientation_error:self.workflow.status.setText('Vector orientation requires review: '+self._orientation_error)

    def refresh(self):
        source=self.source()
        if self.canvas.sequence is not source:self.canvas.set_sequence(source)
        if source is not None and self.opening.currentIndex()==1:self.canvas.set_selection(self.input.start.value()-1,self.input.end.value())
        self.preview.sync_source()

    def select_position(self,position):
        if self.preparation.currentIndex()==1:return
        source=self.source()
        if source is None or not 0<=position<len(source):return
        self.opening.setCurrentIndex(0);self.input.start.setValue(position+1)

    def select_region(self,start,end):
        if self.preparation.currentIndex()==1:return
        source=self.source()
        if source is None or not 0<=start<end<=len(source):return
        self.opening.setCurrentIndex(1);self.input.start.setValue(start+1);self.input.end.setValue(end)

    def select_feature(self,feature):
        if feature is None:return
        from core.cloning_regions import selection_arc
        source=self.source()
        if source is None:return
        arc=selection_arc(feature.parts or [(feature.start,feature.end)],len(source),False)
        if arc is None:self.workflow.status.setText('Select a contiguous replacement region; this feature has separate or origin-crossing parts.');return
        self.select_region(*arc)

    def backbone(self):
        source=self.source()
        if source is None:raise ValueError('Choose a vector source before previewing insertion.')
        if source.file_metadata.get('strandedness')=='single':raise ValueError('Golden Gate requires a double-stranded vector.')
        if self._orientation_error:raise ValueError('Vector orientation requires review: '+self._orientation_error)
        if self.preparation.currentIndex()==1:
            digest=self._digest_plan();return digest.backbone,digest.original_origin,digest.source
        self.direct_digest=None
        mode=self.opening.currentIndex()
        if mode==2:
            if source.is_circular:raise ValueError('Full prepared backbone requires a linear source document.')
            return source.clone(),0,source
        if not source.is_circular:raise ValueError('Use a circular vector for insertion/replacement, or choose a full prepared linear backbone.')
        a=self.input.start.value()-1;b=self.input.end.value() if mode==1 else a
        if not 0<=a<=b<=len(source):raise ValueError('Choose valid contiguous vector replacement coordinates.')
        backbone=Sequence(name=source.name,seq=source.seq[b:]+source.seq[:a],topology='linear')
        segments=[]
        if b<len(source):segments.append((b,len(source),0,1))
        if a:segments.append((0,a,len(source)-b,1))
        if len(backbone)<48:raise ValueError('Retain at least 48 bases of backbone for scarless PCR preparation.')
        counts=transfer_segments(source,backbone,segments,report_outside=True)
        backbone.comments=f'Retained backbone; replacement boundaries {a+1}–{b}. {counts["omitted"]} interrupted/removed annotations omitted.'
        # Keep the original first base when it survives; otherwise begin at the
        # first retained downstream base. Orientation changes define a new origin.
        origin=len(source)-b if a and b<len(source) else 0
        return backbone,origin,source

    def _digest_plan(self):
        from cloning.golden_gate_vector_digest import digest_vector
        from core.compatibility import content_fingerprint
        source=self.source()
        if source is None:raise ValueError('Choose a vector source.')
        key=(self.owner._enzyme_combo.currentText(),content_fingerprint(source))
        if key!=self._digest_key or self.direct_digest is None:
            self.direct_digest=digest_vector(source,key[0]);self._digest_key=key
        return self.direct_digest

    def _automatic_preparation(self,*_):
        import json
        source=self.source()
        if source is None:return
        key=(source.seq,json.dumps(source.chemistry,sort_keys=True),self.owner._enzyme_combo.currentText())
        if key==self._auto_key:return
        self._auto_key=key
        try:self._digest_plan();choice=1
        except ValueError:choice=0;self.direct_digest=None
        self.preparation.setCurrentIndex(choice)
        if not source.is_circular and choice==0:self.opening.setCurrentIndex(2)
        self._update_controls()

    def _update_controls(self):
        pcr=self.preparation.currentIndex()==0;mode=self.opening.currentIndex()
        self.opening.setEnabled(pcr);self.input.start.setEnabled(pcr and mode!=2);self.input.end.setEnabled(pcr and mode==1)
        if not pcr:note='Existing Type IIS sites define the retained backbone and both fixed fusion overhangs. No vector PCR is simulated.'
        elif mode==1:note='Replace one contiguous region. Vector replacement across the origin is not supported here.'
        elif mode==2:note='Use the whole explicitly prepared linear backbone.'
        else:note='Insert before the selected start base. The end coordinate is unused.'
        self.input.region_note.setText(note)
        self.preview.coordinate_input=pcr
        self.preview._hint='Select vector DNA to replace, or click a position for insertion.' if pcr else 'Existing Type IIS sites define the vector ends. Select bases or annotations to inspect the source.'
        self.preview.notice.setText(self.preview._hint)

    def use_main_selection(self,automatic=False):
        getter=getattr(self.owner,'_get_viewer',None);viewer=getter() if getter else None
        if viewer is None:return
        source=viewer.canvas().sequence
        if source is None:return
        parts=viewer.get_selected_ranges()
        from core.cloning_regions import selection_arc
        arc=selection_arc(parts,len(source),False) if parts else None
        if parts and arc is None:self.workflow.status.setText('Choose one contiguous vector replacement region.');return
        if arc is None:
            selected=viewer.get_selected_range();position=selected[0] if selected else 0
            arc=(position,position)
        self.input.name.setText(source.name);self.input.text.setPlainText(source.seq);self.input._source_sequence=source.clone();self.input.orientation.setCurrentIndex(0)
        self.input.start.setValue(arc[0]+1);self.input.end.setValue(max(1,arc[1]));self.input.source_changed.emit()
        self.opening.setCurrentIndex(1 if arc[0]<arc[1] else 0)
        if not automatic:self.preparation.setCurrentIndex(0)
        self.changed()
