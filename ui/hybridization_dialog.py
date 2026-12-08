from PySide6.QtWidgets import (QDialog,QVBoxLayout,QFormLayout,QSpinBox,QDoubleSpinBox,
    QLabel,QTableWidget,QTableWidgetItem,QDialogButtonBox,QPushButton,QCheckBox)
from core.hybridization import binding_sites
from core.commands import DocumentCommand


class HybridizationDialog(QDialog):
    def __init__(self,core,parent=None):
        super().__init__(parent);self.core=core;self.setWindowTitle("Primer Hybridization Parameters")
        self.resize(650,440);layout=QVBoxLayout(self);form=QFormLayout()
        settings=core.sequence.hybridization if core.sequence is not None else {}
        self.match=QSpinBox();self.match.setRange(1,100);self.match.setValue(settings.get("min_match",12))
        self.tm=QDoubleSpinBox();self.tm.setRange(-50,100);self.tm.setSuffix(" °C");self.tm.setValue(settings.get("min_tm",0))
        form.addRow("Minimum matching bases at 3′ end:",self.match)
        form.addRow("Minimum annealing Tm:",self.tm);layout.addLayout(form)
        self.mismatch=QCheckBox("Allow a single isolated internal mismatch");self.mismatch.setChecked(settings.get("allow_mismatch",False));layout.addWidget(self.mismatch)
        self.five=QCheckBox("Show additional sites that match the 5′ end but not the 3′ end");self.five.setChecked(settings.get("show_5prime",False));layout.addWidget(self.five)
        self.five_match=QSpinBox();self.five_match.setRange(1,100);self.five_match.setValue(settings.get("min_5prime",15))
        form.addRow("Minimum 5′ match for additional sites:",self.five_match)
        note=QLabel("Both strands are searched. 5′ tails are excluded from annealing Tm (DNA_NN3/DNA_IMM1, default salt/concentration). A 5′-only site cannot support primer extension and is display-only. Unsupported mismatch Tm values are unavailable. Save as a Govinde document to retain settings.")
        note.setWordWrap(True);layout.addWidget(note)
        button=QPushButton("Preview Binding Sites");button.clicked.connect(self.preview);layout.addWidget(button)
        self.table=QTableWidget(0,7);self.table.setHorizontalHeaderLabels(["Primer","Reference bases","Strand","Matched bases","Annealing Tm","Site type","Mismatches"])
        self.table.setEditTriggers(QTableWidget.NoEditTriggers);layout.addWidget(self.table)
        self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        self.buttons.accepted.connect(self.apply);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.match.valueChanged.connect(self.invalidate);self.tm.valueChanged.connect(self.invalidate)
        self.mismatch.toggled.connect(self.invalidate);self.five.toggled.connect(self.invalidate);self.five_match.valueChanged.connect(self.invalidate)
        self.matches=[];self.preview()

    def invalidate(self,*_):
        self.matches=[];self.table.setRowCount(0);self.status.setText("Parameters changed. Preview or apply to recalculate.")

    def preview(self):
        self.matches=[];self.table.setRowCount(0);sequence=self.core.sequence
        if sequence is None:return False
        try:
            for index,primer in enumerate(sequence.primers):
                hits=binding_sites(sequence.seq,primer.sequence,sequence.is_circular,self.match.value(),self.tm.value(),self.mismatch.isChecked(),self.five.isChecked(),self.five_match.value())
                self.matches.append(hits)
                for start,end,strand,length,tm,kind,mismatches in hits:
                    row=self.table.rowCount();self.table.insertRow(row)
                    for column,value in enumerate((primer.name,f"{start+1}–{end}"+(" (wrap)" if end>len(sequence) else ""),"+" if strand>0 else "−",length,"unavailable" if tm is None else f"{tm:.1f} °C","3′ anchored" if kind=="3prime" else "5′ only — not extendable",mismatches)):
                        self.table.setItem(row,column,QTableWidgetItem(str(value)))
            self.table.resizeColumnsToContents()
            missing=sum(not hits for hits in self.matches)
            self.status.setText(f"{self.table.rowCount()} binding sites; {missing} primers without a site. Ambiguous primer bases are not thermodynamically interpreted.")
            return True
        except ValueError as exc:self.status.setText(str(exc));return False

    def apply(self):
        if not self.preview():return
        settings=dict(enabled=True,min_match=self.match.value(),min_tm=self.tm.value(),allow_mismatch=self.mismatch.isChecked(),show_5prime=self.five.isChecked(),min_5prime=self.five_match.value())
        hits=self.matches
        def mutate(sequence):
            sequence.hybridization=settings.copy()
            for primer,sites in zip(sequence.primers,hits):
                sites=[site for site in sites if site[5]=="3prime"]
                preferred=next((site for site in sites if site[:3]==(primer.start,primer.end,primer.strand)),sites[0] if sites else None)
                if preferred:primer.start,primer.end,primer.strand=preferred[:3]
                else:primer.start=primer.end=-1
        self.core.do(DocumentCommand("primer","Updated primer hybridization parameters",mutate))
        self.accept()
