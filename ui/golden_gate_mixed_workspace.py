"""Per-fragment Golden Gate preparation within the existing staged workspace."""
from types import SimpleNamespace
from copy import deepcopy
from PySide6.QtCore import QObject,Qt
from PySide6.QtWidgets import QComboBox,QFormLayout,QLabel,QDialog,QVBoxLayout,QTableWidget,QTableWidgetItem,QHeaderView,QLineEdit,QDialogButtonBox
from ui.form_wheel_guard import protect_form_wheels
from core.compatibility import content_fingerprint
from cloning.golden_gate_mixed import MixedComponent,plan_mixed,inspect_direct,resolve_fusions

class GoldenGateMixedWorkspace(QObject):
    def __init__(self,owner):
        super().__init__(owner);self.owner=owner;self.plan=None;self.overhangs=None;self.overhang_key=None
        self.preparation=QComboBox();self.preparation.addItems(['Run PCR and digest','Digest existing Type IIS sites'])
        self.preparation.setToolTip('Preparation belongs to the selected fragment. Direct digestion uses its full loaded source and requires an appropriate pair of existing sites.')
        self.preparation.currentIndexChanged.connect(self.changed)
        self.note=QLabel();self.note.setWordWrap(True);self.label=QLabel('Prepare this fragment:')
        layout=owner._table.parentWidget().layout();index=next(i for i in range(layout.count()) if layout.itemAt(i).widget() is owner._table)
        form=QFormLayout();form.addRow(self.label,self.preparation);layout.insertLayout(index+1,form);layout.insertWidget(index+2,self.note)
        owner._table.currentCellChanged.connect(self.sync);owner._table.itemChanged.connect(self._item_changed)
        owner._input_mode.currentIndexChanged.connect(self.sync);self.sync()
        protect_form_wheels(owner._workflow)

    def preparation_at(self,row):
        item=self.owner._table.item(row,1);metadata=item.data(Qt.UserRole) if item else None
        return metadata.get('gg_preparation','pcr') if isinstance(metadata,dict) else 'pcr'

    def enabled(self):return self.owner._input_mode.currentIndex()==2 and any(self.preparation_at(row)=='digest' for row in range(self.owner._table.rowCount()))

    def _item_changed(self,item):
        if item.row()==self.owner._table.currentRow() and item.column()==1:self.sync()

    def sync(self,*_):
        row=self.owner._table.currentRow();visible=self.owner._input_mode.currentIndex()==2
        self.label.setVisible(visible);self.preparation.setVisible(visible);self.note.setVisible(visible)
        self.preparation.setEnabled(row>=0)
        blocked=self.preparation.blockSignals(True);self.preparation.setCurrentIndex(1 if self.preparation_at(row)=='digest' else 0);self.preparation.blockSignals(blocked)
        direct=self.preparation.currentIndex()==1
        self.note.setText('Uses the full source with existing inward-facing Type IIS sites. Its fixed fusion ends are retained once; no PCR primers are invented. Select map annotations to inspect the source.' if direct else 'PCR amplifies the selected region. In a mixed assembly, fixed digest ends determine adjacent PCR tails; added fusion bases remain once in the product. Review Product Sequence.')
        preview=next(p for p in self.owner._workflow.previews if p.map is self.owner._workflow.fragment_map)
        preview.coordinate_input=visible and not direct;preview.origin_input=visible and not direct
        if visible:
            preview._hint='Existing Type IIS sites define this fragment. Select bases or annotations to inspect the full source.' if direct else 'Select a contiguous donor region, including one circular-origin arc, to define the fragment.'
            preview.notice.setText(preview._hint)

    def changed(self,*_):
        row=self.owner._table.currentRow();item=self.owner._table.item(row,1)
        if item is None:return
        metadata=item.data(Qt.UserRole);source=self.owner._fragment_source(row)
        current=source.seq if source is not None else ''
        metadata=deepcopy(metadata) if isinstance(metadata,dict) and metadata.get('sequence')==current else {'sequence':current}
        metadata['gg_preparation']='digest' if self.preparation.currentIndex()==1 else 'pcr'
        item.setData(Qt.UserRole,metadata);self.overhangs=None;self.overhang_key=None;self.owner._workflow.invalidate();self.sync()

    def components(self):
        owner=self.owner;golden=getattr(owner,'golden',None);parts=[];origin=0;direct_vector=None
        if golden is not None and golden.active():
            backbone,origin,parent=golden.backbone();direct_vector=golden.direct_digest
            parts.append(MixedComponent(parent.clone() if direct_vector else backbone,'digest' if direct_vector else 'pcr',True,parent_source=None if direct_vector else parent.clone(),selection='Retained vector backbone'))
        for row in range(owner._table.rowCount()):
            full=owner._fragment_source(row)
            if full is None or not full.seq:raise ValueError(f'Choose DNA for fragment {row+1}.')
            mode=self.preparation_at(row);selected=full if mode=='digest' else owner._selected_gg_source(row)
            parts.append(MixedComponent(selected.clone(),mode,parent_source=full.clone() if mode=='pcr' and selected.seq!=full.seq else None,selection='Selected donor region'))
        key=(owner._enzyme_combo.currentText(),owner._circular.isChecked(),tuple((content_fingerprint(c.source),c.preparation,c.vector) for c in parts))
        return parts,origin,direct_vector,key

    def simulate(self):
        o=self.owner;parts,origin,direct_vector,key=self.components()
        wanted=self.overhangs if self.overhang_key==key else None
        plan=plan_mixed(parts,key[0],circular=key[1],overhangs=wanted,origin=origin,ligation_data=o._ligation_data,**o._gg_primer_options)
        self.plan=plan
        adapter=SimpleNamespace(mixed_plan=plan,product=plan.product,sources=[c.source for c in parts],prepared=plan.prepared,primers=plan.primers,contexts=plan.contexts,junctions=[(0,s) for s in plan.overhangs],trims=[(0,len(c.source)) for c in parts],enzyme=plan.enzyme,report=plan.report,parent_sources=[c.parent_source for c in parts],product_primers=plan.product_primers,primer_pairs=plan.primer_pairs,direct_vector=direct_vector)
        o._scarless_plan=adapter
        blocked=o._primers.blockSignals(True)
        try:o._display_gg_primers(plan.primers,plan.contexts)
        finally:o._primers.blockSignals(blocked)
        o._prepared_components.setHorizontalHeaderLabels(['Fragment','Left overhang','Right overhang','Input size']);o._prepared_components.setRowCount(len(parts))
        for row,(component,fragment) in enumerate(zip(parts,plan.digested)):
            for col,value in enumerate((component.source.name,fragment.overhang_5p,fragment.overhang_3p,f'{len(plan.prepared[row][1]):,} bp')):
                item=QTableWidgetItem(value);item.setToolTip(value);o._prepared_components.setItem(row,col,item)
        diagram=SimpleNamespace(components=[SimpleNamespace(source=c.source,vector=c.vector) for c in parts],preparation_steps=[dict(kind=('PCR / ' if c.preparation=='pcr' else 'Direct ')+plan.enzyme+' digest',sequence=f.insert) for c,f in zip(parts,plan.digested)],junctions=[('','',s) for s in plan.overhangs],junction_labels=[s+' · 5′ overhang'+(' · closure' if key[1] and i==len(plan.overhangs)-1 else ' →') for i,s in enumerate(plan.overhangs)],report=lambda:plan.report)
        o._gg_diagram.set_plan(diagram);o._result.setPlainText(plan.report);o._last=(plan.product,plan.report)
        o._show_btn.setEnabled(True);o._inspect_prepared.setEnabled(True);o._primer_export.setEnabled(bool(plan.primers));o._primer_details.setEnabled(bool(plan.primers));o._copy_gg_primers.setEnabled(bool(plan.primers))
        for control in (o._primers,o._primer_details,o._primer_export,o._copy_gg_primers,o._choose_gg_primers_button):control.setVisible(bool(plan.primers))
        o._workflow.refresh_sources();o._preview_fragment()

    def adjust(self):
        try:
            parts,origin,direct_vector,key=self.components();enzyme=key[0]
            direct=[inspect_direct(c.source,enzyme) if c.preparation=='digest' else None for c in parts]
            values,fixed=resolve_fusions(parts,direct,enzyme,key[1],self.overhangs if self.overhang_key==key else None)
        except ValueError as error:self.owner._result.setPlainText(str(error));return
        dialog=QDialog(self.owner);dialog.setWindowTitle('Adjust Golden Gate Fusion Overhangs');dialog.resize(850,460);layout=QVBoxLayout(dialog)
        note=QLabel('Existing digest ends are fixed. Editable junction overhangs are added in PCR tails and retained once; template bases are preserved. Review the resulting sequence before assembly.');note.setWordWrap(True);layout.addWidget(note)
        table=QTableWidget(len(values),3);table.setHorizontalHeaderLabels(['Junction','Fusion overhang','Preparation']);table.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch);table.setEditTriggers(QTableWidget.NoEditTriggers);layout.addWidget(table)
        fields=[]
        for row,value in enumerate(values):
            table.setItem(row,0,QTableWidgetItem(parts[row].source.name+' → '+parts[(row+1)%len(parts)].source.name));field=QLineEdit(value);field.setMaxLength(len(value));field.setReadOnly(fixed[row]);table.setCellWidget(row,1,field);fields.append(field)
            table.setItem(row,2,QTableWidgetItem('Fixed by digest' if fixed[row] else 'Added by PCR tails'))
        status=QLabel();status.setWordWrap(True);layout.addWidget(status);buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);layout.addWidget(buttons)
        def accept():
            try:plan_mixed(parts,enzyme,circular=key[1],origin=origin,overhangs=[field.text().upper() for field in fields],ligation_data=self.owner._ligation_data,**self.owner._gg_primer_options)
            except ValueError as error:status.setText(str(error));return
            dialog.accept()
        buttons.accepted.connect(accept);buttons.rejected.connect(dialog.reject)
        try:
            if dialog.exec():
                self.overhangs=[field.text().upper() for field in fields];self.overhang_key=key;self.owner._workflow.preview()
        finally:dialog.deleteLater()
