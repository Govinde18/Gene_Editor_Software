"""Saved, editable gel scenes with optional measured distance standards."""
import json
from pathlib import Path
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QPushButton,QComboBox,QLabel,QTextEdit,QSplitter,QWidget,QFileDialog,QMessageBox,QFormLayout,QLineEdit,QTableWidget,QTableWidgetItem,QHeaderView)
from PySide6.QtCore import Qt
from ui.gel_panel import GelCanvas,LADDERS
from core.gel_calibration import validate_gel,load_calibration
from core.protein import _atomic_text


class GelWorkbench(QDialog):
    def __init__(self,lanes=None,parent=None):
        super().__init__(parent);self.setWindowTitle('Calibrated and Saved Gel Workbench');self.resize(1100,760)
        layout=QVBoxLayout(self);row=QHBoxLayout()
        self.ladder=QComboBox();self.ladder.addItems(LADDERS);row.addWidget(self.ladder)
        for title,slot in [('Load Gel…',self.load),('Save Gel…',self.save),('Load Calibration…',self.load_calibration),('Measured Standards…',self.edit_calibration),('Estimated Mode',self.clear_calibration),('Export…',self.export)]:
            button=QPushButton(title);button.clicked.connect(slot);row.addWidget(button)
        layout.addLayout(row);split=QSplitter(Qt.Horizontal);layout.addWidget(split,1)
        self.canvas=GelCanvas();split.addWidget(self.canvas)
        panel=QWidget();right=QVBoxLayout(panel)
        help=QLabel('Lanes: one per line as name: 100, 200, 1000. Values are linear DNA fragment sizes in bp. A measured calibration applies only to its recorded gel conditions; out-of-range fragments are not extrapolated.')
        help.setWordWrap(True);right.addWidget(help)
        self.lanes=QTextEdit();self.lanes.setPlainText('\n'.join(name+': '+', '.join(map(str,sizes)) for name,sizes in (lanes or [])));right.addWidget(self.lanes)
        right.addWidget(QLabel('Custom ladder sizes, comma-separated (used with Custom):'))
        self.custom=QTextEdit();self.custom.setMaximumHeight(70);self.custom.setPlainText('10000, 3000, 1000, 500, 100');right.addWidget(self.custom)
        apply=QPushButton('Update Lanes');apply.clicked.connect(self.update_scene);right.addWidget(apply)
        self.status=QLabel('Schematic display. No measured calibration loaded.');self.status.setWordWrap(True);right.addWidget(self.status)
        split.addWidget(panel);split.setSizes([650,400]);self.ladder.currentTextChanged.connect(self.update_scene);self.update_scene()

    def configuration(self):
        lanes=[]
        for line in self.lanes.toPlainText().splitlines():
            if not line.strip():continue
            name,values=line.split(':',1);lanes.append([name.strip(),[int(s.strip()) for s in values.split(',') if s.strip()]])
        sizes=[int(s.strip()) for s in self.custom.toPlainText().split(',') if s.strip()] if self.ladder.currentText()=='Custom' else LADDERS[self.ladder.currentText()]
        return validate_gel(dict(format='gge-gel',version=1,lanes=lanes,ladder=sorted(sizes,reverse=True),ladder_name=self.ladder.currentText(),calibration=self.canvas.calibration))

    def update_scene(self,*_):
        try:
            data=self.configuration();self.canvas.ladder_name=self.ladder.currentText();self.canvas.custom_ladder=data['ladder'];self.canvas.set_lanes(data['lanes'])
            if self.canvas.calibration:
                from core.gel_calibration import migration_mm
                missing=sum(migration_mm(s,self.canvas.calibration) is None for _,sizes in data['lanes'] for s in sizes)
                c=self.canvas.calibration['conditions']
                self.status.setText(f"Measured source: {self.canvas.calibration['source']}\n{c['buffer']}; {c['agarose_percent']:g}% agarose; {c['field_v_cm']:g} V/cm; {c['run_minutes']:g} min; {c['gel_length_mm']:g} mm.\n{missing} sample fragments outside calibration range are not plotted. Band brightness/diffusion remain illustrative.")
            else:self.status.setText('Published linear-dsDNA mobility estimate at 1% agarose, 5 V/cm, 60 min, 80 mm. Not calibrated to a particular gel or buffer. Band brightness/diffusion are illustrative.')
        except (ValueError,TypeError) as exc:self.status.setText(str(exc))

    def load_calibration(self):
        path,_=QFileDialog.getOpenFileName(self,'Load measured gel calibration','','Calibration (*.json)')
        if path:
            try:self.canvas.calibration=load_calibration(path);self.update_scene()
            except (OSError,ValueError) as exc:self.status.setText(str(exc))

    def clear_calibration(self):self.canvas.calibration=None;self.update_scene()

    def edit_calibration(self):
        from core.gel_calibration import validate_calibration
        dialog=QDialog(self);dialog.setWindowTitle('Measured Gel Standards');dialog.resize(650,650);layout=QVBoxLayout(dialog)
        info=QLabel('Enter measured migration distances from the wells and the conditions of that experiment. Empty distances are excluded; at least three standards are required. No curve is inferred from ladder sizes alone.')
        info.setWordWrap(True);layout.addWidget(info);form=QFormLayout();layout.addLayout(form)
        existing=self.canvas.calibration or {};conditions=existing.get('conditions',{})
        source=QLineEdit(existing.get('source',''));form.addRow('Gel / measurement source',source)
        fields={}
        for key,label in [('buffer','Buffer'),('agarose_percent','Agarose (%)'),('field_v_cm','Electric field (V/cm)'),('run_minutes','Run time (min)'),('gel_length_mm','Usable gel length (mm)')]:
            field=QLineEdit(str(conditions.get(key,'')));fields[key]=field;form.addRow(label,field)
        points=existing.get('points',[[bp,''] for bp in self.canvas.ladder_sizes()]);table=QTableWidget(len(points),2)
        table.setHorizontalHeaderLabels(['DNA size (bp)','Measured distance (mm)']);table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        for i,(bp,dist) in enumerate(points):table.setItem(i,0,QTableWidgetItem(str(bp)));table.setItem(i,1,QTableWidgetItem(str(dist)))
        layout.addWidget(table);row=QHBoxLayout();add=QPushButton('Add Standard');add.clicked.connect(lambda:table.insertRow(table.rowCount()));row.addWidget(add)
        status=QLabel();status.setWordWrap(True);layout.addWidget(status)
        def apply():
            try:
                values={key:(w.text().strip() if key=='buffer' else float(w.text())) for key,w in fields.items()}
                points=[]
                for i in range(table.rowCount()):
                    if table.item(i,1) and table.item(i,1).text().strip():points.append([int(table.item(i,0).text()),float(table.item(i,1).text())])
                self.canvas.calibration=validate_calibration(dict(format='gge-gel-calibration',version=1,source=source.text().strip(),conditions=values,points=points))
                self.update_scene();dialog.accept()
            except (ValueError,TypeError,AttributeError) as exc:status.setText(str(exc))
        use=QPushButton('Use These Measurements');use.clicked.connect(apply);row.addWidget(use);layout.addLayout(row);dialog.exec()

    def load(self):
        path,_=QFileDialog.getOpenFileName(self,'Open saved gel','','Gel scene (*.ggegel *.json)')
        if not path:return
        try:
            if Path(path).stat().st_size>200_000:raise ValueError('Saved gel exceeds 200 kB')
            data=validate_gel(json.loads(Path(path).read_text(encoding='utf-8')))
            self.canvas.calibration=data.get('calibration');self.custom.setPlainText(', '.join(map(str,data['ladder'])))
            self.ladder.setCurrentText('Custom');self.lanes.setPlainText('\n'.join(name+': '+', '.join(map(str,sizes)) for name,sizes in data['lanes']));self.update_scene()
        except (OSError,ValueError,TypeError) as exc:self.status.setText(str(exc))

    def save(self):
        try:data=self.configuration()
        except (ValueError,TypeError) as exc:self.status.setText(str(exc));return
        path,_=QFileDialog.getSaveFileName(self,'Save gel configuration','gel.ggegel','Gel scene (*.ggegel)')
        if path:
            try:_atomic_text(path,json.dumps(data,indent=2));self.status.setText('Saved complete lane, ladder and calibration configuration.')
            except OSError as exc:self.status.setText(str(exc))

    def export(self):
        from ui.publication_export import PublicationExportDialog
        PublicationExportDialog(self.canvas,None,self).exec()
