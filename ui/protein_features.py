"""Clickable protein feature/domain overview and editable coordinate table."""
from PySide6.QtWidgets import QWidget,QVBoxLayout,QTableWidget,QTableWidgetItem,QHeaderView,QPushButton,QHBoxLayout,QDialog,QFormLayout,QLineEdit,QSpinBox,QDialogButtonBox,QMessageBox,QFileDialog,QCheckBox,QComboBox
from PySide6.QtGui import QPainter,QColor,QPen,QAction,QKeySequence
from PySide6.QtCore import Qt,Signal,QRectF
from dataclasses import replace
import ui.theme as theme
from core.protein_locations import feature_parts,location_text,parse_segments,location_key


class ProteinFeatureMap(QWidget):
    selected=Signal(int)
    def __init__(self):super().__init__();self.record=None;self.boxes=[];self.setMinimumHeight(190);self.setFocusPolicy(Qt.StrongFocus);theme.subscribe(self.update)
    def paintEvent(self,event):
        p=QPainter(self);p.setRenderHint(QPainter.Antialiasing);p.fillRect(self.rect(),QColor(theme.c('bg')));self.boxes=[]
        if not self.record:return
        n=len(self.record.sequence);span=max(1,self.width()-50);p.setPen(QColor(theme.c('text')));p.drawText(20,18,f'{self.record.name} · {n:,} amino-acid symbols');p.drawLine(25,40,self.width()-25,40)
        lanes=[]
        for i,f in sorted(enumerate(self.record.features),key=lambda pair:(pair[1]['start'],pair[1]['end'])):
            x=25+span*f['start']/n;right=25+span*f['end']/n
            lane=next((j for j,end in enumerate(lanes) if end<x-4),len(lanes))
            if lane==len(lanes):lanes.append(right)
            else:lanes[lane]=right
            if lane>=5:continue
            parts=feature_parts(f);y=50+lane*22
            if len(parts)>1:
                p.setPen(QPen(QColor(theme.c('text_dim')),1,Qt.DashLine));p.drawLine(int(x),y+9,int(right),y+9)
            for part_index,(a,b) in enumerate(parts):
                box=QRectF(25+span*a/n,y,max(3,span*(b-a)/n),18);p.fillRect(box,QColor('#4c8dff'));p.setPen(QColor('white'))
                if part_index==0:p.drawText(box.adjusted(3,0,-3,0),Qt.AlignVCenter,p.fontMetrics().elidedText(f['name'],Qt.ElideRight,max(0,int(box.width()-6))))
                self.boxes.append((box,i))
        p.setPen(QColor(theme.c('text_dim')));p.drawText(25,self.height()-8,'All features remain available in the table; crowded map lanes are limited to five.')
    def mousePressEvent(self,event):
        for box,index in self.boxes:
            if box.contains(event.position()):self.setFocus();self.selected.emit(index);return


class ProteinFeatures(QWidget):
    def __init__(self,workspace):
        super().__init__();self.workspace=workspace;layout=QVBoxLayout(self);self.map=ProteinFeatureMap();layout.addWidget(self.map)
        self.table=QTableWidget(0,4);self.table.setHorizontalHeaderLabels(['Feature','Type','Residues','Notes']);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);layout.addWidget(self.table,1);self.table.cellClicked.connect(lambda row,col:self.select(row));self.map.selected.connect(self.select)
        self.table.cellDoubleClicked.connect(lambda row,col:self.show_sequence(row))
        row=QHBoxLayout()
        for label,slot in [('Add Feature…',lambda:self.edit()),('Edit Selected…',lambda:self.edit(self.table.currentRow())),('Remove Selected',self.remove),('Copy Domain Residues',self.copy_domain),('Export GenPept…',self.export)]:
            b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row)
        copy=QAction(self);copy.setShortcut(QKeySequence.Copy);copy.setShortcutContext(Qt.WidgetWithChildrenShortcut);copy.triggered.connect(self.copy_domain);self.addAction(copy)
    def refresh(self):
        record=self.workspace.document.record;self.map.record=record;self.map.update();self.table.setRowCount(len(record.features))
        for row,f in enumerate(record.features):
            for col,text in enumerate((f['name'],f.get('type','region'),location_text(f,record.sequence),f.get('notes',''))):
                item=QTableWidgetItem(text);item.setToolTip(text);self.table.setItem(row,col,item)
    def select(self,index):
        if not 0<=index<len(self.workspace.document.record.features):return
        f=self.workspace.document.record.features[index];self.table.selectRow(index);self.workspace.select_feature_parts(f)
    def show_sequence(self,index):
        if 0<=index<len(self.workspace.document.record.features):
            f=self.workspace.document.record.features[index];self.workspace.select_feature_parts(f,show_sequence=True)
    def copy_domain(self):
        row=self.table.currentRow()
        if 0<=row<len(self.workspace.document.record.features):self.select(row);self.workspace.sequence_view.copy()
    def edit(self,index=None):
        record=self.workspace.document.record;features=list(record.features)
        f=features[index] if index is not None and 0<=index<len(features) else dict(name='Feature',type='Region',start=0,end=min(10,len(record.sequence)),notes='')
        dialog=QDialog(self);dialog.setWindowTitle('Protein Feature');form=QFormLayout(dialog);name=QLineEdit(f['name']);kind=QLineEdit(f.get('type','Region'));notes=QLineEdit(f.get('notes',''));start=QSpinBox();end=QSpinBox()
        for s,value in ((start,f['start']+1),(end,f['end'])):s.setRange(1,len(record.sequence));s.setValue(value)
        for title,widget in [('Name',name),('Type',kind),('First residue',start),('Last residue',end),('Notes',notes)]:form.addRow(title,widget)
        joined=QCheckBox('Separated segments');joined.setChecked(bool(f.get('parts')));segments=QLineEdit('; '.join(f'{a+1}–{b}' for a,b in feature_parts(f)));operator=QComboBox();operator.addItems(['join','order']);operator.setCurrentText(f.get('location_operator','join'));form.addRow(joined);form.addRow('Segments (1-based; separated by ;)',segments);form.addRow('Segment relationship',operator)
        def controls(enabled):start.setEnabled(not enabled);end.setEnabled(not enabled);segments.setEnabled(enabled);operator.setEnabled(enabled)
        joined.toggled.connect(controls);controls(joined.isChecked())
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);form.addRow(buttons)
        if dialog.exec()!=QDialog.Accepted:return
        proposed=dict(f,name=name.text(),type=kind.text(),start=start.value()-1,end=end.value(),notes=notes.text())
        try:
            if joined.isChecked():
                parts=parse_segments(segments.text(),len(record.sequence));proposed.update(parts=parts,start=min(a for a,b in parts),end=max(b for a,b in parts),location_operator=operator.currentText())
            else:proposed.pop('parts',None);proposed.pop('location_operator',None)
            if location_key(proposed)!=location_key(f):proposed.pop('source_location',None)
            if index is None or not 0<=index<len(features):features.append(proposed)
            else:features[index]=proposed
            self.workspace.document.update(replace(record,features=features));self.workspace.refresh()
        except ValueError as exc:QMessageBox.warning(self,'Invalid feature',str(exc))
    def remove(self):
        index=self.table.currentRow();record=self.workspace.document.record
        if 0<=index<len(record.features):self.workspace.document.update(replace(record,features=[f for i,f in enumerate(record.features) if i!=index]));self.workspace.refresh()
    def export(self):
        p,_=QFileDialog.getSaveFileName(self,'Export protein annotations','protein.gp','GenPept (*.gp)')
        if p:
            try:
                from core.protein import export_protein_genpept
                export_protein_genpept(self.workspace.document.record,p)
            except (OSError,ValueError) as exc:QMessageBox.warning(self,'Export failed',str(exc))
