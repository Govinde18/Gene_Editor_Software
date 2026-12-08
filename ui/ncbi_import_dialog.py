from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QLineEdit,QComboBox,QPushButton,QLabel,QHBoxLayout,QTableWidget,QTableWidgetItem,QHeaderView
from PySide6.QtCore import Signal
from ui.analysis_job import AnalysisJob


class NCBIImportDialog(QDialog):
    records_requested=Signal(object)
    def __init__(self,parent=None):
        super().__init__(parent);self.resize(800,520);self.setWindowTitle('Import Sequences from NCBI');layout=QVBoxLayout(self)
        note=QLabel('Fetch public records by accession. Only the accessions and optional contact email are sent to NCBI; no local sequence or file is uploaded. Review records before opening independent documents.');note.setWordWrap(True);layout.addWidget(note)
        form=QFormLayout();self.ids=QLineEdit();self.ids.setPlaceholderText('For example: L09137.2, J01749.1');self.molecule=QComboBox();self.molecule.addItems(['DNA','RNA','protein']);self.email=QLineEdit()
        for label,widget in [('Accessions (up to 20)',self.ids),('Record type',self.molecule),('Contact email (optional)',self.email)]:form.addRow(label,widget)
        layout.addLayout(form);row=QHBoxLayout();fetch=QPushButton('Fetch and Review');fetch.clicked.connect(self.fetch);row.addWidget(fetch);cancel=QPushButton('Cancel Request');row.addWidget(cancel)
        self.open_button=QPushButton('Open Reviewed Records');self.open_button.setEnabled(False);self.open_button.clicked.connect(self.open_records);row.addWidget(self.open_button);layout.addLayout(row)
        self.table=QTableWidget(0,3);self.table.setHorizontalHeaderLabels(['Name','Type','Length']);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);self.table.setEditTriggers(QTableWidget.NoEditTriggers);layout.addWidget(self.table,1)
        self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status);self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.status.setText);cancel.clicked.connect(self.job.cancel);self.finished.connect(lambda *_:self.job.cancel());self.records=[]
        for control in (self.ids,self.email):control.textChanged.connect(self.invalidate)
        self.molecule.currentTextChanged.connect(self.invalidate)
    def invalidate(self,*_):self.job.cancel();self.records=[];self.table.setRowCount(0);self.open_button.setEnabled(False)
    def fetch(self):
        import re
        self.invalidate();ids=[v for v in re.split(r'[\s,;]+',self.ids.text().strip()) if v]
        self.status.setText('Fetching accession records from NCBI…');self.job.start('ncbi_import',accessions=ids,molecule=self.molecule.currentText(),email=self.email.text().strip())
    def completed(self,records):
        self.records=records;self.table.setRowCount(len(records))
        for i,e in enumerate(records):
            r=e['record'];seq=r.get('seq',r.get('sequence',''))
            for j,text in enumerate((r.get('name','Record'),e['kind'],str(len(seq)))):self.table.setItem(i,j,QTableWidgetItem(text))
        self.open_button.setEnabled(bool(records));self.status.setText('Records are ready for review. Opening creates independent unsaved documents.')
    def open_records(self):
        if self.records:self.records_requested.emit(self.records);self.accept()
