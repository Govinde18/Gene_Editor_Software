"""Read-only saved primer annotation evidence with guarded navigation and export."""
from PySide6.QtCore import Qt,Signal,QTimer
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,QTableWidgetItem,QHeaderView,QPlainTextEdit,QSplitter,QPushButton,QFileDialog,QApplication
from core.primer_review_archive import validate_review,review_status,review_text,export_review_tsv,site_key
from core.primers import Primer
from ui.primer_site_review import binding_region
import ui.theme as theme


class SavedPrimerReview(QDialog):
    position_requested=Signal(object)
    def __init__(self,core,parent=None,target_current=None):
        # Reject inconsistent evidence before creating a Qt child window.
        review=validate_review(core.sequence.file_metadata.get('primer_library_review') if core.sequence else None)
        super().__init__(parent);self.core=core;self.review=review;self.target_current=target_current or (lambda:True);self._cache=None;self.state=None
        self.setWindowTitle(core.display_name+' — Saved Primer Annotation Review');self.resize(1200,760);layout=QVBoxLayout(self)
        self.heading=QLabel('Saved annotation snapshot for '+core.display_name+' — read only. Estimates are not recalculated, and no primer sites can be applied here.');self.heading.setTextFormat(Qt.PlainText);self.heading.setWordWrap(True);layout.addWidget(self.heading)
        self.status=QLabel();self.status.setWordWrap(True);self.status.setTextFormat(Qt.PlainText);layout.addWidget(self.status)
        self.table=QTableWidget(len(review['sites']),7);self.table.setHorizontalHeaderLabels(['Primer','Saved region (1-based)','Strand','Annealed nt','5′ prefix nt','Saved Tm (°C)','Annotation present now']);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows);self.table.setSelectionMode(QTableWidget.SingleSelection);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        for row,site in enumerate(review['sites']):
            p=Primer.from_dict(site['primer'])
            for col,value in enumerate([p.name,binding_region(p,review['length']),'Forward (+)' if p.strand==1 else 'Reverse (−)',str(site['annealed_length']),str(len(site['prefix'])),f"{site['tm']:.1f}" if site['tm'] is not None else 'Unavailable','']):
                item=QTableWidgetItem(value);item.setToolTip(value);self.table.setItem(row,col,item)
        self.details=QPlainTextEdit();self.details.setReadOnly(True);self.details.setLineWrapMode(QPlainTextEdit.NoWrap);self.details.setStyleSheet(f'QPlainTextEdit {{font-family: "{theme.mono_font(10).family()}"; font-size: 10pt;}}')
        split=QSplitter(Qt.Vertical);split.addWidget(self.table);split.addWidget(self.details);split.setSizes([330,250]);layout.addWidget(split,1)
        buttons=QHBoxLayout();self.go=QPushButton('Show Saved Region in Sequence');self.go.clicked.connect(self.navigate);buttons.addWidget(self.go)
        copy=QPushButton('Copy Selected Evidence');copy.clicked.connect(self.copy_evidence);buttons.addWidget(copy)
        export=QPushButton('Export Review TSV…');export.clicked.connect(self.export);buttons.addWidget(export);buttons.addStretch();close=QPushButton('Close');close.clicked.connect(self.reject);buttons.addWidget(close);layout.addLayout(buttons)
        self.table.itemSelectionChanged.connect(self.describe);self.table.cellDoubleClicked.connect(lambda *_:self.navigate())
        self.timer=QTimer(self);self.timer.setInterval(400);self.timer.timeout.connect(self.refresh_status);self.timer.start();self.finished.connect(lambda *_:self.timer.stop())
        self.refresh_status();self.table.selectRow(0)
    def available(self):
        try:return self.target_current() and self.core.sequence is not None
        except (RuntimeError,ReferenceError):return False
    def refresh_status(self,*_):
        available=self.available();sequence=self.core.sequence if available else None
        # Avoid repeated hashing of an unchanged source on the idle timer.
        key=(sequence.seq,sequence.is_circular,tuple(site_key(p) for p in sequence.primers)) if sequence is not None else None
        if self.state is not None and key==self._cache:return
        self._cache=key;self.state=review_status(self.review,sequence)
        count=sum(self.state['present']);self.status.setText(self.state['reason']+(f' {count}/{len(self.review["sites"])} saved annotation keys are present in the current source document.' if available else ' Annotation presence is unavailable. Return to the original open DNA tab to navigate.'))
        for row,present in enumerate(self.state['present']):self.table.item(row,6).setText('Yes' if present else 'No / unavailable')
        self.describe()
    def describe(self):
        row=self.table.currentRow();valid=self.state is not None and 0<=row<len(self.review['sites']);self.go.setEnabled(valid and self.state['reference_matches'] and self.available())
        if valid:self.details.setPlainText(review_text(self.review,self.state,row))
    def navigate(self):
        self.refresh_status();row=self.table.currentRow()
        if self.available() and self.state['reference_matches'] and 0<=row<len(self.review['sites']):self.position_requested.emit(Primer.from_dict(self.review['sites'][row]['primer']))
    def copy_evidence(self):
        self.refresh_status();row=self.table.currentRow()
        if 0<=row<len(self.review['sites']):QApplication.clipboard().setText(review_text(self.review,self.state,row))
    def export(self):
        path,_=QFileDialog.getSaveFileName(self,'Export saved primer evidence','primer-review.tsv','Tab-separated review (*.tsv)')
        if not path:return
        self.refresh_status()
        try:
            from core.protein import _atomic_text
            _atomic_text(path,export_review_tsv(self.review,self.state))
        except OSError as error:self.status.setText('Could not export review: '+str(error))
