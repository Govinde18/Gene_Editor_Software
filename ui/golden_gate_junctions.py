"""Choose literal fusion windows without changing the intended product DNA."""
from PySide6.QtWidgets import QDialog,QVBoxLayout,QLabel,QTableWidget,QTableWidgetItem,QComboBox,QDialogButtonBox,QHeaderView
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from cloning.golden_gate_scarless import junction_candidates,choose_junctions
from cloning.gibson import _rc


class GoldenGateJunctionDialog(QDialog):
    def __init__(self,sources,enzyme,circular,offsets=None,parent=None,*,fixed=None):
        super().__init__(parent);self.sources=sources;self.width=GOLDEN_GATE_ENZYMES[enzyme]['overhang'];self.circular=circular
        self.setWindowTitle('Adjust Golden Gate Overhangs');self.resize(850,510)
        layout=QVBoxLayout(self);label=QLabel('Move the overhang window across each fusion. The product DNA stays unchanged. Avoid self-complementary and duplicate/reverse-complement overhangs. Automatic choice here uses sequence constraints, not measured ligation optimization.')
        label.setWordWrap(True);layout.addWidget(label)
        self.fixed=dict(fixed or {});requested=list(offsets) if offsets is not None else [None]*(len(sources) if circular else len(sources)-1)
        for i,value in self.fixed.items():requested[i]=value
        chosen=choose_junctions([s.seq for s in sources],self.width,circular,requested)
        self.table=QTableWidget(len(chosen),3);self.table.setHorizontalHeaderLabels(['Junction','Flanking DNA (left | right)','Fusion overhang'])
        self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(2,QHeaderView.ResizeToContents)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers);layout.addWidget(self.table,1);self.choices=[]
        for i,(offset,overhang) in enumerate(chosen):
            left,right=sources[i],sources[(i+1)%len(sources)]
            self.table.setItem(i,0,QTableWidgetItem(left.name+' → '+right.name))
            context=QTableWidgetItem(left.seq[-15:]+' | '+right.seq[:15]);context.setToolTip('The vertical bar marks the intended fragment boundary. Overhang bases are retained exactly once.');self.table.setItem(i,1,context)
            combo=QComboBox()
            for k,s in junction_candidates(left.seq,right.seq,self.width):
                if s==_rc(s):continue
                combo.addItem(f'{s}  ({k} left + {self.width-k} right)',k)
            combo.setCurrentIndex(combo.findData(offset));self.table.setCellWidget(i,2,combo);self.choices.append(combo)
            if i in self.fixed:combo.setEnabled(False);combo.setToolTip('Fixed by the directly digested vector end.')
        self.error=QLabel();self.error.setWordWrap(True);layout.addWidget(self.error)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject);layout.addWidget(buttons)
        from ui.form_wheel_guard import protect_form_wheels
        protect_form_wheels(self)

    def accept(self):
        values=[combo.currentData() for combo in self.choices]
        if any(values[i]!=value for i,value in self.fixed.items()):self.error.setText('Direct-vector fusion overhangs are fixed.');return
        try:choose_junctions([s.seq for s in self.sources],self.width,self.circular,values)
        except ValueError as error:self.error.setText(str(error));return
        self.offsets=values;super().accept()
