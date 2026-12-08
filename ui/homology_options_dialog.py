"""Draft primer settings: cancellation never changes the cloning workspace."""
from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QLabel,QSpinBox,QDoubleSpinBox,QComboBox,QLineEdit,QDialogButtonBox,QCheckBox,QTableWidget,QTableWidgetItem,QHeaderView
from PySide6.QtCore import Qt

class HomologyOptionsDialog(QDialog):
    def __init__(self,owner,parent=None):
        super().__init__(parent);self._gibson=getattr(owner,'gibson',None);self._junction_count=self._gibson.boundary_count() if self._gibson else owner._inserts.list.count()+1;self.setWindowTitle('Choose Overlapping PCR Primers');self.resize(650,570)
        direct=bool(self._gibson and self._gibson.plan is not None and not self._gibson.plan.primers)
        if direct:self.setWindowTitle('Assembly Options')
        layout=QVBoxLayout(self);intro=QLabel('Set exact terminal-overlap criteria for the prepared vector and fragments. Apply Options recalculates the sequence proposal; no PCR primers are created.' if direct else 'Set overlap and primer-binding parameters for the selected vector and fragments. Choose Primers recalculates the sequence proposal.');intro.setWordWrap(True);layout.addWidget(intro)
        form=QFormLayout();layout.addLayout(form);self.controls={};self._enabled={}
        fields=[('_design_mode','Design convention'),('_preparation','Vector preparation'),('_allocation','Allocate overlap'),('_overlap','Default overlap length'),('_junction_lengths','Individual junction lengths'),('_tm','Annealing Tm target'),('_min_anneal','Minimum annealing length'),('_max_anneal','Maximum annealing length')]
        if self._gibson:fields.extend([('_overlap_tm','Minimum overlap Tm'),('_junction_tms','Individual overlap Tm targets')])
        for attr,label in fields:
            original=getattr(owner,attr)
            if isinstance(original,QComboBox):
                control=QComboBox();control.addItems([original.itemText(i) for i in range(original.count())]);control.setCurrentIndex(original.currentIndex())
            elif isinstance(original,QDoubleSpinBox):
                control=QDoubleSpinBox();control.setRange(original.minimum(),original.maximum());control.setDecimals(original.decimals());control.setValue(original.value());control.setSuffix(original.suffix())
            elif isinstance(original,QSpinBox):
                control=QSpinBox();control.setRange(original.minimum(),original.maximum());control.setValue(original.value());control.setSuffix(' bp')
            else:
                control=QLineEdit(original.text());control.setPlaceholderText(original.placeholderText())
            self._enabled[attr]=original.isEnabled();control.setEnabled(original.isEnabled());self.controls[attr]=control
            if attr in ('_junction_lengths','_junction_tms'):control.setParent(self);control.hide()
            else:form.addRow(label+':',control)
        self._overlap_label=form.labelForField(self.controls['_overlap'])
        self.custom_lengths=QCheckBox('Set individual junction lengths');layout.addWidget(self.custom_lengths)
        if self._gibson:self.custom_lengths.setText('Set individual junction length and Tm targets')
        self.junctions=QTableWidget(self._junction_count,3 if self._gibson else 2);self.junctions.setHorizontalHeaderLabels(['Junction','Minimum overlap (bp)','Minimum Tm (°C)'] if self._gibson else ['Junction','Overlap (bp)']);self.junctions.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch);self.junctions.verticalHeader().setDefaultSectionSize(30);self.junctions.setMinimumHeight(38+min(4,self._junction_count)*30);self.junctions.setMaximumHeight(180);self.junctions.setEditTriggers(QTableWidget.NoEditTriggers);layout.addWidget(self.junctions)
        vector_source=self._gibson.source() if self._gibson else owner.core.sequence
        vector=(vector_source.name or 'Vector') if vector_source else 'Vector'
        names=[vector]+[(owner._insert.name.text() if i==owner._inserts.list.currentRow() else owner._inserts.list.item(i).data(Qt.UserRole).get('name','')) or f'Insert {i+1}' for i in range(owner._inserts.list.count())]
        if self._gibson and self._gibson.mode.currentIndex()==2:names=names[1:]
        raw=self.controls['_junction_lengths'].text().strip()
        try:lengths=[int(s.strip()) for s in raw.split(',')] if raw else []
        except ValueError:lengths=[]
        for row in range(self._junction_count):
            item=QTableWidgetItem(names[row]+' → '+names[(row+1)%len(names)]);item.setToolTip(item.text());self.junctions.setItem(row,0,item)
            spin=QSpinBox();spin.setRange(15,60);spin.setValue(lengths[row] if len(lengths)==self._junction_count else self.controls['_overlap'].value());self.junctions.setCellWidget(row,1,spin)
            if self._gibson:
                try:targets=[float(s.strip()) for s in self.controls['_junction_tms'].text().split(',')]
                except ValueError:targets=[]
                tm=QDoubleSpinBox();tm.setRange(20,80);tm.setValue(targets[row] if len(targets)==self._junction_count else self.controls['_overlap_tm'].value());self.junctions.setCellWidget(row,2,tm)
        self.custom_lengths.setChecked(bool(raw));self.custom_lengths.toggled.connect(self._custom_changed)
        self.controls['_overlap'].valueChanged.connect(self._default_lengths)
        if self._gibson:self.controls['_overlap_tm'].valueChanged.connect(self._default_lengths)
        self.controls['_design_mode'].currentIndexChanged.connect(self._mode_state);self._mode_state()
        if self._gibson:
            form.setRowVisible(self.controls['_design_mode'],False)
            if self._gibson.mode.currentIndex()==2:form.setRowVisible(self.controls['_preparation'],False)
            for col in (1,2):self.junctions.horizontalHeader().setSectionResizeMode(col,QHeaderView.ResizeToContents)
        if direct:
            for attr in ('_preparation','_allocation','_tm','_min_anneal','_max_anneal'):form.setRowVisible(self.controls[attr],False)
            self.controls['_allocation'].setCurrentIndex(0)
        notice=QLabel('Each junction uses the shortest overlap meeting its minimum length and Tm (maximum 60 bp). Direct fragments retain the longest compatible overlap. Split allocation applies when both neighbours use PCR. Tm uses application reaction defaults; reaction kinetics are not simulated.' if self._gibson else 'Overlap is the entire shared junction in Exact junction overlaps mode. Split overlaps require vector PCR. Tm values are estimates; reaction kinetics are not simulated.');notice.setWordWrap(True);layout.addWidget(notice)
        if self._gibson and not getattr(self._gibson,'supports_overlap_tm',True):
            form.setRowVisible(self.controls['_overlap_tm'],False);self.junctions.setColumnHidden(2,True)
            self.custom_lengths.setText('Set individual junction overlap lengths')
            notice.setText('Each PCR junction uses the specified terminal overlap length. Direct fragments retain the longest compatible overlap. Split allocation applies only between two PCR-prepared neighbours. Annealing Tm uses application defaults; In-Fusion reaction chemistry and yield are not predicted.')
        if direct:notice.setText('Prepared fragments retain the longest exact terminal overlap meeting the minimum length and, where enabled, estimated Tm target, up to 60 bp. These options do not add tails or simulate PCR, folding, reaction chemistry or yield.')
        self.validation=QLabel();self.validation.setWordWrap(True);layout.addWidget(self.validation)
        buttons=QDialogButtonBox(QDialogButtonBox.Cancel);self.choose=buttons.addButton('Apply Options' if direct else 'Choose Primers',QDialogButtonBox.AcceptRole);buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject);layout.addWidget(buttons)
        from ui.form_wheel_guard import protect_form_wheels
        protect_form_wheels(self)
    def _mode_state(self,*_):
        exact=self.controls['_design_mode'].currentIndex()==0
        for key in ('_preparation','_allocation','_junction_lengths'):self.controls[key].setEnabled(exact and self._enabled[key])
        self.custom_lengths.setEnabled(exact and self._enabled['_junction_lengths']);self.junctions.setVisible(exact and self.custom_lengths.isChecked())
        self._overlap_label.setText('Default overlap length:' if exact else 'Homology tail per primer:')
    def _custom_changed(self,checked):
        if not checked:self.controls['_junction_lengths'].clear()
        self._mode_state();self._default_lengths()
    def _default_lengths(self,*_):
        if not self.custom_lengths.isChecked():
            for row in range(self._junction_count):self.junctions.cellWidget(row,1).setValue(self.controls['_overlap'].value())
            if self._gibson:
                for row in range(self._junction_count):self.junctions.cellWidget(row,2).setValue(self.controls['_overlap_tm'].value())
    def values(self):
        result={key:(c.currentIndex() if isinstance(c,QComboBox) else c.value() if isinstance(c,(QSpinBox,QDoubleSpinBox)) else c.text()) for key,c in self.controls.items()}
        if self.custom_lengths.isChecked():result['_junction_lengths']=','.join(str(self.junctions.cellWidget(row,1).value()) for row in range(self._junction_count))
        if self._gibson:result['_junction_tms']=','.join(str(self.junctions.cellWidget(row,2).value()) for row in range(self._junction_count)) if self.custom_lengths.isChecked() else ''
        return result
    def accept(self):
        data=self.values()
        if data['_min_anneal']>data['_max_anneal']:
            self.validation.setText('Minimum annealing length cannot exceed maximum.');return
        if not self._gibson and data['_design_mode']==0 and data['_allocation']==1 and data['_preparation']!=1:
            self.validation.setText('Choose PCR amplify vector to split overlaps across primers.');return
        if self._gibson and data['_allocation']==1:
            collection=self._gibson.owner._inserts;collection._store()
            flags=[collection.list.item(i).data(Qt.UserRole).get('gibson_pcr',True) for i in range(collection.list.count())]
            if self._gibson.mode.currentIndex()!=2:flags.insert(0,data['_preparation']==1)
            pairs=list(zip(flags,flags[1:]))+([(flags[-1],flags[0])] if self._gibson.circular.isChecked() else [])
            if not any(a and b for a,b in pairs):
                self.validation.setText('Choose PCR amplify vector or two neighbouring PCR fragments to split an overlap.' if self._gibson.mode.currentIndex()!=2 else 'Both neighbours of an overlap must use PCR before it can be split.');return
        text=data['_junction_lengths'].strip()
        if data['_design_mode']==0 and text:
            try:lengths=[int(s.strip()) for s in text.split(',')]
            except ValueError:self.validation.setText('Use comma-separated whole-number junction lengths.');return
            if any(not 15<=n<=60 for n in lengths):self.validation.setText('Each junction length must be between 15 and 60 bp.');return
            if len(lengths)!=self._junction_count:self.validation.setText(f'Provide {self._junction_count} junction lengths, one per boundary.');return
        super().accept()
