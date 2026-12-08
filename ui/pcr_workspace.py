"""Annotated template, inline ordered oligos and product review for everyday PCR."""
from PySide6.QtCore import Qt,Signal
from PySide6.QtWidgets import (QLabel,QWidget,QVBoxLayout,QHBoxLayout,QFormLayout,QTabWidget,QSplitter,
    QComboBox,QLineEdit,QPushButton,QCheckBox,QScrollArea,QDialog,QDialogButtonBox,QDoubleSpinBox,QSpinBox)
from core.compatibility import content_fingerprint
from core.chemistry import pcr_chemistry
from ui.cloning_preview import CloningPreview
import ui.theme as theme


class PCRStatusLabel(QLabel):
    text_changed=Signal(str)
    def setText(self,text):super().setText(text);self.text_changed.emit(text)


class PCRWorkspace:
    def __init__(self,owner,old_layout):
        self.owner=owner;self._source_signature=None;self._product_signature=None;self._selected_result=None;self._wired_viewer=None
        legacy=QWidget();legacy.setLayout(old_layout)
        outer=QVBoxLayout(owner);outer.setContentsMargins(10,8,10,8)
        split=QSplitter(Qt.Horizontal);outer.addWidget(split,1)
        left=QWidget();left_layout=QVBoxLayout(left);left_layout.setContentsMargins(0,0,0,0)
        self.tabs=QTabWidget();self.tabs.setDocumentMode(True);left_layout.addWidget(self.tabs,1)
        self.source=CloningPreview(coordinate_input=False);self.source.notice.setText('Read-only template. Select the region to amplify, then choose PCR primers. Select saved primers in Sequence or Primers view.')
        self.tabs.addTab(self.source,'Template')
        self.product=CloningPreview(coordinate_input=False,product=True);self.product.notice.setText('No current PCR product. Choose primers and run PCR first.');self.tabs.addTab(self.product,'Product')
        analysis=QScrollArea();analysis.setWidgetResizable(True);analysis.setFrameShape(QScrollArea.NoFrame);analysis.setWidget(legacy);self.tabs.addTab(analysis,'Analysis')
        self.phosphates=[];self.primer_combos=[];self.primer_edits=[];self.primer_info=[]
        for label,old_combo,old_edit in [('Primer 1',owner._fwd_combo,owner._fwd_seq),('Primer 2',owner._rev_combo,owner._rev_seq)]:
            group=QWidget();group_layout=QVBoxLayout(group);group_layout.setContentsMargins(6,4,6,4)
            row=QHBoxLayout();row.addWidget(QLabel(label+':'));combo=QComboBox();combo.setModel(old_combo.model());combo.setMinimumContentsLength(18);combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon);row.addWidget(combo,1);info=QLabel();self.primer_info.append(info);row.addWidget(info);group_layout.addLayout(row)
            edit=QLineEdit();edit.setFont(theme.mono_font(10));edit.setPlaceholderText('Ordered primer, 5′ → 3′');group_layout.addWidget(edit)
            combo.currentIndexChanged.connect(old_combo.setCurrentIndex);old_combo.currentIndexChanged.connect(combo.setCurrentIndex)
            edit.textChanged.connect(old_edit.setText);old_edit.textChanged.connect(edit.setText)
            edit.textChanged.connect(self.refresh)
            options=QHBoxLayout();phosphate=QCheckBox('5′ Phosphorylated');self.phosphates.append(phosphate);options.addWidget(phosphate);options.addStretch()
            reverse=QPushButton('Reverse Complement');reverse.clicked.connect(lambda checked=False,field=edit:self.reverse_primer(field));options.addWidget(reverse);group_layout.addLayout(options)
            self.primer_combos.append(combo);self.primer_edits.append(edit);left_layout.addWidget(group)
            phosphate.toggled.connect(self.refresh)
        split.addWidget(left)
        panel=QWidget();panel.setMinimumWidth(250);panel.setMaximumWidth(340);right=QVBoxLayout(panel)
        right.addWidget(QLabel('Template:'));self.template_name=QLabel();self.template_name.setWordWrap(True);right.addWidget(self.template_name)
        self.choose=QPushButton('Choose PCR Primers…');self.choose.clicked.connect(self.choose_primers);right.addWidget(self.choose)
        right.addWidget(QLabel('Polymerase:'));self.polymerase=QComboBox();self.polymerase.addItems(['Creates Blunt Ends','Creates 3′ A Overhangs','Creates 3′ G Overhangs']);self.polymerase.currentIndexChanged.connect(self.refresh);right.addWidget(self.polymerase)
        right.addWidget(QLabel('Predicted product:'));self.products=QComboBox();self.products.setModel(owner._products.model());self.products.setMinimumContentsLength(15);self.products.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.products.currentIndexChanged.connect(owner._products.setCurrentIndex);owner._products.currentIndexChanged.connect(self.products.setCurrentIndex);right.addWidget(self.products)
        self.calculate=QPushButton('Run PCR');self.calculate.clicked.connect(owner._run);right.addWidget(self.calculate)
        self.cancel=QPushButton('Cancel Search');self.cancel.clicked.connect(owner._cancel_search);self.cancel.hide();right.addWidget(self.cancel)
        self.state=QLabel();self.state.setWordWrap(True);self.state.setAlignment(Qt.AlignCenter);self.state.setMinimumHeight(100);right.addWidget(self.state,1)
        right.addWidget(QLabel('Create product:'));self.product_name=QLineEdit((owner.core.sequence.name if owner.core.sequence is not None else 'Untitled')+'_PCR');self.product_name.textChanged.connect(self.refresh);right.addWidget(self.product_name)
        self.close_after=QCheckBox('and close this window');self.close_after.setChecked(True);right.addWidget(self.close_after)
        buttons=QHBoxLayout();close=QPushButton('Cancel');close.clicked.connect(owner.reject);buttons.addWidget(close)
        self.create=QPushButton('PCR');self.create.setProperty('primary','true');self.create.clicked.connect(self.create_product);buttons.addWidget(self.create);right.addLayout(buttons)
        split.addWidget(panel);split.setSizes([820,280])
        owner._status.text_changed.connect(lambda *_:self.refresh());owner._job.busy_changed.connect(self.busy)
        self.source.primers.cellClicked.connect(lambda row,*_:self.pick_primer(self.source._tree_record(self.source.primers,self.source._primer_records,row)))
        self.source.primers.row_navigated.connect(lambda row,*_:self.pick_primer(self.source._tree_record(self.source.primers,self.source._primer_records,row)))
        self.source.views.currentChanged.connect(self.wire_viewer)
        self.refresh()
        theme.subscribe(self.refresh)

    def wire_viewer(self,*_):
        viewer=self.source.viewer
        if viewer is not None and viewer is not self._wired_viewer:
            self._wired_viewer=viewer;viewer.primer_selected.connect(self.pick_primer)

    def pick_primer(self,primer):
        if primer is None:return
        original=getattr(primer,'_original',primer);side=0 if original.strand>=0 else 1;combo=self.owner._fwd_combo if side==0 else self.owner._rev_combo
        for index in range(1,combo.count()):
            record=combo.itemData(index)
            if record is original or (record is not None and record.to_dict()==original.to_dict()):combo.setCurrentIndex(index);return

    def reverse_primer(self,field):
        from core.sequence import normalize_dna,COMPLEMENT
        try:field.setText(normalize_dna(field.text()).translate(COMPLEMENT)[::-1])
        except ValueError as error:self.state.setText(str(error))

    def busy(self,active):self.calculate.setEnabled(not active);self.cancel.setVisible(active);self.choose.setEnabled(not active)

    def chemistry(self):
        value=pcr_chemistry();result=self.owner.result
        if result is not None:
            for end,primer in (('left',result.fwd),('right',result.rev)):
                flags={box.isChecked() for edit,box in zip(self.primer_edits,self.phosphates) if ''.join(edit.text().split()).upper()==primer.sequence.upper()}
                value[end+'_phosphate']=('yes' if True in flags else 'no') if len(flags)==1 else 'unknown'
        if self.polymerase.currentIndex():value.update(left_type='3prime',right_type='3prime',left_overhang='A' if self.polymerase.currentIndex()==1 else 'G',right_overhang='A' if self.polymerase.currentIndex()==1 else 'G')
        return value

    def refresh(self,*_):
        owner=self.owner;source=owner.core.sequence;signature=content_fingerprint(source) if source is not None else None
        if signature!=self._source_signature:
            initial=self._source_signature is None;self._source_signature=signature;self.source.map.set_sequence(source)
            parts=getattr(owner,'_initial_region',None)
            if initial and parts and source is not None and all(0<=a<b<=len(source) for a,b in parts):self.source.map.set_selection_parts(parts)
            parent=owner.parentWidget()
            if parent is not None and hasattr(parent,'current_tab') and parent.current_tab().core is owner.core:self.source.map.set_enzyme_sites(parent.current_tab().map.canvas._enzyme_sites)
            self.source.sync_source();self.template_name.setText(source.name if source is not None else 'No template')
        result=owner.result;self.create.setEnabled(result is not None and bool(self.product_name.text().strip()))
        if result is not None and result is not self._selected_result:
            n=len(source);end=result.f_start+result.template_span
            self.source.map.set_selection_parts([(result.f_start,min(end,n))]+([(0,end-n)] if end>n else []));self.source.sync_source()
        self._selected_result=result
        for edit,info in zip(self.primer_edits,self.primer_info):
            dna=''.join(edit.text().split()).upper();text=f'{len(dna)}-mer'
            if len(dna)>300:text+=' · use at most 300 nt'
            elif dna:
                from primer_design.tm_calculator import tm_nearest_neighbor
                try:
                    values=sorted({primer.tm for primer in (result.fwd,result.rev) if primer.sequence.upper()==dna}) if result is not None else [tm_nearest_neighbor(dna)]
                    text+=f' · {"annealed " if result is not None else ""}Tm '+(' / '.join(f'{tm:.1f}' for tm in values) if values else 'unavailable')+' °C'
                except ValueError:text+=' · Tm unavailable'
            info.setText(text);info.setToolTip('Before site review: full ordered-oligo Tm. After site review: annealed-segment Tm, excluding unmatched 5′ tails.')
        self.state.setText(f'Ready for PCR\nProduct: {result.size:,} bp' if result is not None else owner._status.text() or 'Please specify two primers.')
        if result is not None and any(self.chemistry()[end+'_phosphate']=='unknown' for end in ('left','right')):self.state.setText(self.state.text()+'\nPhosphorylation is ambiguous for identical primer sequences.')
        color=theme.c('success' if result is not None else 'warning');self.state.setStyleSheet(f'padding:10px; border:1px solid {color}; color:{theme.c("text")}; background:{theme.c("surface2")};')
        self.state.setToolTip(owner._status.text())
        key=(id(result),self.product_name.text(),self.polymerase.currentIndex(),tuple(box.isChecked() for box in self.phosphates)) if result is not None else None
        if key!=self._product_signature:
            self._product_signature=key;model=owner._amplicon_sequence(record_history=False) if result is not None else None
            self.product.map.set_sequence(model);self.product.sync_source();self.product.notice.setText('Read-only predicted PCR product. Complete retained features and primer sites are available in each view.' if model is not None else 'No current PCR product. Choose primers and run PCR first.')

    def choose_primers(self):
        owner=self.owner;source=owner.core.sequence
        if source is None:return
        before=content_fingerprint(source);parts=self.source.map._selection_parts or ([self.source.map._selection] if self.source.map._selection else [])
        if not parts:parts=getattr(owner,'_initial_region',None) or [(0,len(source))]
        from core.cloning_regions import selection_arc
        arc=selection_arc(parts,len(source),source.is_circular)
        start,end=(arc[0]+1,arc[1]) if arc is not None else (min(a for a,b in parts)+1,max(b for a,b in parts))
        dialog=QDialog(owner);dialog.setWindowTitle('Choose PCR Primers');layout=QVBoxLayout(dialog);form=QFormLayout();layout.addLayout(form)
        first=QSpinBox();last=QSpinBox()
        for box,value in ((first,start),(last,end)):box.setRange(1,len(source));box.setValue(value);box.setGroupSeparatorShown(True)
        form.addRow('Region first base:',first);form.addRow('Region last base:',last)
        target=QDoubleSpinBox();target.setRange(45,75);target.setValue(60);target.setSuffix(' °C');form.addRow('Target Tm for PCR primers:',target)
        note=QLabel('Choose terminal 18–35 nt primers near the target Tm, then review all binding-site pairs. Specificity and reaction success require experimental assessment.');note.setWordWrap(True);layout.addWidget(note)
        if arc is None:note.setText('The selected regions contain gaps. These proposed genomic endpoints include intervening bases. Review the continuous PCR region before choosing primers.')
        error=QLabel();error.setWordWrap(True);layout.addWidget(error);buttons=QDialogButtonBox(QDialogButtonBox.Cancel);buttons.addButton('Choose Primers',QDialogButtonBox.AcceptRole);layout.addWidget(buttons);chosen=[]
        def apply():
            if owner.core.sequence is not source or content_fingerprint(source)!=before:error.setText('Template changed. Reopen primer choice.');return
            from core.pcr_primer_choice import choose_pcr_primers
            try:chosen.append(choose_pcr_primers(source,first.value(),last.value(),target.value()))
            except ValueError as problem:error.setText(str(problem));return
            dialog.accept()
        buttons.accepted.connect(apply);buttons.rejected.connect(dialog.reject)
        try:
            if dialog.exec()!=QDialog.Accepted or not chosen:return
            pair=chosen[0];owner._fwd_combo.setCurrentIndex(0);owner._rev_combo.setCurrentIndex(0);owner._fwd_seq.setText(pair.forward);owner._rev_seq.setText(pair.reverse);owner._run()
        finally:dialog.deleteLater()

    def create_product(self):
        if not self.product_name.text().strip():self.state.setText('Name the PCR product first.');return
        if self.owner._current_product():
            product=self.owner._amplicon_sequence()
            if product is None:return
            self.owner.open_in_new_tab.emit(product)
            if self.close_after.isChecked():self.owner.accept()
