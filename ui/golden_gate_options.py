"""Transactional Golden Gate enzyme and PCR settings dialogs."""
import json
from PySide6.QtCore import Qt,QSettings
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QFormLayout,QLabel,QListWidget,
    QListWidgetItem,QComboBox,QDialogButtonBox,QPushButton,QDoubleSpinBox,
    QSpinBox,QLineEdit)
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES,normalized_settings
from restriction.enzyme_db import ENZYME_DB


def settings_store():return QSettings('Govinde','Govinde Gene Editor')


def read_settings(store=None):
    try:data=json.loads((store or settings_store()).value('cloning/golden_gate_enzymes','{}'))
    except (TypeError,ValueError):data={}
    return normalized_settings(data)


class GoldenGateEnzymesDialog(QDialog):
    def __init__(self,parent=None,store=None):
        super().__init__(parent);self.store=store or settings_store()
        self.setWindowTitle('Golden Gate Settings');self.resize(620,560)
        layout=QVBoxLayout(self)
        label=QLabel('Choose the enzymes offered in Golden Gate Assembly and the default enzyme. Entries describe supported cut geometry; reaction conditions and efficiency must be checked with the supplier.')
        label.setWordWrap(True);layout.addWidget(label)
        self.find=QLineEdit();self.find.setPlaceholderText('Find enzyme or recognition sequence');layout.addWidget(self.find)
        self.enzymes=QListWidget();layout.addWidget(self.enzymes,1)
        self.default=QComboBox();form=QFormLayout();form.addRow('Default Golden Gate enzyme:',self.default);layout.addLayout(form)
        self.note=QLabel();layout.addWidget(self.note)
        reset=QPushButton('Restore Defaults');reset.clicked.connect(lambda:self.populate(normalized_settings()));layout.addWidget(reset)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject);layout.addWidget(buttons)
        self.enzymes.itemChanged.connect(self._selection_changed);self.find.textChanged.connect(self._filter)
        self.populate(read_settings(self.store))

    def populate(self,data):
        self.enzymes.blockSignals(True);self.enzymes.clear()
        for name in sorted(GOLDEN_GATE_ENZYMES):
            e=GOLDEN_GATE_ENZYMES[name];item=QListWidgetItem(f'{name}    {e["pattern"]}    {e["overhang"]}-nt 5′ overhang')
            item.setData(Qt.UserRole,name);item.setFlags(item.flags()|Qt.ItemIsUserCheckable)
            item.setCheckState(Qt.Checked if name in data['enzymes'] else Qt.Unchecked)
            item.setToolTip(ENZYME_DB[name]['notation']+'\nSuppliers (catalogue snapshot): '+(', '.join(ENZYME_DB[name].get('suppliers',[])) or 'not listed'))
            self.enzymes.addItem(item)
        self.enzymes.blockSignals(False);self._selection_changed();self.default.setCurrentText(data['default']);self._filter(self.find.text())

    def _selection_changed(self,*_):
        previous=self.default.currentText();names=self.selected()
        self.default.clear();self.default.addItems(names)
        if previous in names:self.default.setCurrentText(previous)
        self.note.setText(f'{len(names)} selected · {len(GOLDEN_GATE_ENZYMES)} supported geometries')

    def selected(self):
        return [self.enzymes.item(i).data(Qt.UserRole) for i in range(self.enzymes.count()) if self.enzymes.item(i).checkState()==Qt.Checked]

    def _filter(self,text):
        for i in range(self.enzymes.count()):
            item=self.enzymes.item(i);item.setHidden(text.casefold() not in item.text().casefold())

    def accept(self):
        if not self.selected():self.note.setText('Select at least one enzyme.');return
        self.value=dict(enzymes=self.selected(),default=self.default.currentText())
        self.store.setValue('cloning/golden_gate_enzymes',json.dumps(self.value));super().accept()


class GoldenGatePrimerOptions(QDialog):
    def __init__(self,owner,parent=None):
        super().__init__(parent);self.setWindowTitle('Choose Golden Gate PCR Primers');self.resize(530,360)
        layout=QVBoxLayout(self);form=QFormLayout();layout.addLayout(form)
        self.tm=QDoubleSpinBox();self.tm.setRange(45,75);self.tm.setValue(owner._gg_primer_options['target_tm']);self.tm.setSuffix(' °C')
        self.minimum=QSpinBox();self.minimum.setRange(15,45);self.minimum.setValue(owner._gg_primer_options['min_anneal'])
        self.maximum=QSpinBox();self.maximum.setRange(15,45);self.maximum.setValue(owner._gg_primer_options['max_anneal'])
        self.clamp=QLineEdit(owner._gg_primer_options['clamp']);self.clamp.setMaxLength(9)
        for name,control in [('Target annealing Tm:',self.tm),('Minimum annealing length:',self.minimum),('Maximum annealing length:',self.maximum),('Bases upstream of enzyme site:',self.clamp)]:form.addRow(name,control)
        label=QLabel('Use 2–9 A/C/G/T bases upstream of the recognition site. Check supplier guidance for efficient end digestion. Tm is calculated for the template-binding segment using application defaults; added tails are excluded.')
        label.setWordWrap(True);layout.addWidget(label);self.error=QLabel();self.error.setWordWrap(True);layout.addWidget(self.error)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.button(QDialogButtonBox.Ok).setText('Choose Primers')
        buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject);layout.addWidget(buttons)

    def accept(self):
        clamp=self.clamp.text().strip().upper()
        if not 2<=len(clamp)<=9 or set(clamp)-set('ACGT'):
            self.error.setText('Enter 2–9 unambiguous A/C/G/T bases upstream of the enzyme site.');return
        if self.minimum.value()>self.maximum.value():self.error.setText('Minimum annealing length must not exceed maximum length.');return
        self.value=dict(target_tm=self.tm.value(),min_anneal=self.minimum.value(),max_anneal=self.maximum.value(),clamp=clamp)
        super().accept()
