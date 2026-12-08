from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,QPushButton,QTableWidget,QTableWidgetItem,QTextEdit,QSpinBox,QSplitter
from PySide6.QtCore import Signal
from cloning.multisite import sites,plan_multisite


class MultiSiteDialog(QDialog):
    product_requested=Signal(object)
    def __init__(self,window):
        super().__init__(window);self.window=window;self.product=None;self.setWindowTitle('MultiSite Gateway LR');self.resize(1050,700)
        self.cores=[window._tabs.widget(i).core for i in range(window._tabs.count()) if window._tabs.widget(i).core.sequence is not None]
        self.sources=[c.sequence.clone() for c in self.cores]
        layout=QVBoxLayout(self);note=QLabel('Choose annotated destination/entry documents in product order. Sites must be labelled attL/attR with a numbered family. Shared crossover sequence must be unambiguous; a reviewed gateway_core qualifier can resolve site ambiguity. This is a sequence proposal, not a kit-efficiency model.');note.setWordWrap(True);layout.addWidget(note)
        row=QHBoxLayout();self.vector=QComboBox();self.vector.addItems([d.name for d in self.sources]);row.addWidget(QLabel('Destination'));row.addWidget(self.vector);self.left=QComboBox();self.right=QComboBox();row.addWidget(self.left);row.addWidget(self.right)
        self.count=QSpinBox();self.count.setRange(2,4);self.count.setValue(3);row.addWidget(QLabel('Entries'));row.addWidget(self.count);layout.addLayout(row)
        self.table=QTableWidget(0,3);self.table.setHorizontalHeaderLabels(['Entry document','Left site','Right site']);layout.addWidget(self.table);self.report=QTextEdit();self.report.setReadOnly(True)
        from ui.map_widget import MapWidget
        self.product_map=MapWidget();split=QSplitter();split.addWidget(self.product_map);split.addWidget(self.report);split.setSizes([560,440]);layout.addWidget(split,1)
        row=QHBoxLayout();preview=QPushButton('Preview Product');preview.clicked.connect(self.preview);row.addWidget(preview);self.open=QPushButton('Open Reviewed Product');self.open.setEnabled(False);self.open.clicked.connect(self.open_product);row.addWidget(self.open);layout.addLayout(row)
        self.vector.currentIndexChanged.connect(self.refresh_vector);self.left.currentIndexChanged.connect(self.invalidate);self.right.currentIndexChanged.connect(self.invalidate);self.count.valueChanged.connect(self.refresh_entries);self.refresh_vector();self.refresh_entries()
    def invalidate(self,*_):
        self.product=None;self.open.setEnabled(False)
        if hasattr(self,'product_map'):self.product_map.hide()
    def refresh_vector(self,*_):
        self.invalidate();self.left.clear();self.right.clear()
        if self.sources:
            labels=[f.label for f in sites(self.sources[self.vector.currentIndex()])];self.left.addItems(labels);self.right.addItems(labels);self.right.setCurrentIndex(max(0,len(labels)-1))
    def refresh_entries(self,*_):
        self.invalidate();self.table.setRowCount(self.count.value())
        for row in range(self.count.value()):
            source=QComboBox();source.addItems([d.name for d in self.sources]);left=QComboBox();right=QComboBox()
            def update(index,row=row,left=left,right=right):
                self.invalidate();left.clear();right.clear()
                if self.sources:
                    labels=[f.label for f in sites(self.sources[index])];left.addItems(labels);right.addItems(labels);right.setCurrentIndex(max(0,len(labels)-1))
            source.currentIndexChanged.connect(update);update(0)
            left.currentIndexChanged.connect(self.invalidate);right.currentIndexChanged.connect(self.invalidate)
            for col,widget in enumerate((source,left,right)):self.table.setCellWidget(row,col,widget)
    def preview(self):
        self.invalidate()
        try:
            if not self.sources:raise ValueError('Open annotated source documents first')
            vector=self.sources[self.vector.currentIndex()];entries=[self.sources[self.table.cellWidget(i,0).currentIndex()] for i in range(self.count.value())];pairs=[(self.table.cellWidget(i,1).currentText(),self.table.cellWidget(i,2).currentText()) for i in range(self.count.value())]
            self.product,report=plan_multisite(vector,entries,(self.left.currentText(),self.right.currentText()),pairs);self.report.setPlainText(report);self.product_map.set_sequence(self.product);self.product_map.show();self.open.setEnabled(True)
        except ValueError as exc:self.report.setPlainText(str(exc))
    def open_product(self):
        if self.product:
            from core.experiment_history import link_product
            if any(c.sequence is None or c.sequence.to_dict()!=s.to_dict() for c,s in zip(self.cores,self.sources)):
                self.invalidate();self.report.setPlainText('A source document changed; reopen the workflow and preview again.');return
            core=self.cores[self.vector.currentIndex()]
            link_product(core,self.product,'Reviewed MultiSite LR proposal',kind='Gateway');self.product_requested.emit(self.product)
