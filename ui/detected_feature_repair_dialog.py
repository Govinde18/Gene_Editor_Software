"""Side-by-side saved/proposed coding-order review with guarded explicit Apply."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,QTableWidgetItem,QHeaderView,QTabWidget,QPlainTextEdit,QPushButton,QSplitter
from core.detected_feature_repair import review_coding_orders,apply_coding_orders
from core.sequence import Sequence
from ui.cloning_preview import CloningPreview


class DetectedFeatureRepairDialog(QDialog):
    def __init__(self,core,library,parent=None,target_current=None):
        review=review_coding_orders(core.sequence,library)
        super().__init__(parent);self.core=core;self.review=review;self.target_current=target_current or (lambda:True);self.applied_count=0;self.valid=True
        self._dna=core.sequence.seq;self._topology=core.sequence.topology;self._features={p.feature_index:core.sequence.features[p.feature_index].copy() for p in review.proposals}
        self.setWindowTitle('Review Detected Coding Order');self.resize(1200,850);layout=QVBoxLayout(self)
        intro=QLabel('Review older exact feature detections that cross the circular origin. Compare the saved and proposed order before applying. DNA, names, notes, primers and translation settings remain unchanged.');intro.setWordWrap(True);intro.setTextFormat(Qt.PlainText);layout.addWidget(intro)
        scope=QLabel(f'Target: {review.source_name or "Untitled DNA"} · {review.source_length:,} bp · {review.features_scanned:,} annotations scanned against the loaded library.');scope.setTextFormat(Qt.PlainText);scope.setWordWrap(True);layout.addWidget(scope)
        self.table=QTableWidget(len(review.proposals),6);self.table.setHorizontalHeaderLabels(['Apply','Feature','Saved regions','Proposed regions','Protein before','Protein after']);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows);self.table.setSelectionMode(QTableWidget.SingleSelection);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.table.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch)
        regions=lambda parts:'; '.join(f'{a+1:,}–{b:,}' for a,b in parts)
        for row,p in enumerate(review.proposals):
            item=QTableWidgetItem();item.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);item.setCheckState(Qt.Checked);self.table.setItem(row,0,item)
            for column,value in enumerate([p.name,regions(p.before_parts),regions(p.after_parts),p.protein_before,p.protein_after],1):
                text=value if len(value)<=50 else value[:47]+'…';item=QTableWidgetItem(text);item.setToolTip(value);self.table.setItem(row,column,item)
        self.previews=QTabWidget();self.before=CloningPreview(coordinate_input=False);self.after=CloningPreview(coordinate_input=False);self.previews.addTab(self.before,'Saved Order');self.previews.addTab(self.after,'Proposed Order');self.previews.setCurrentIndex(1)
        split=QSplitter(Qt.Vertical);split.addWidget(self.table);split.addWidget(self.previews);split.setSizes([170,480]);layout.addWidget(split,1)
        self.details=QPlainTextEdit();self.details.setReadOnly(True);self.details.setMaximumHeight(110);layout.addWidget(self.details)
        self.omitted=QPlainTextEdit();self.omitted.setReadOnly(True);self.omitted.setMaximumHeight(85);self.omitted.setPlainText('\n'.join(name+': '+reason for index,name,reason in review.omitted) or 'No unsupported historical candidates were found.');layout.addWidget(self.omitted)
        self.status=QLabel(f'{len(review.proposals):,} exact-evidence correction'+('s' if len(review.proposals)!=1 else '')+f' available; {len(review.omitted):,} candidates left unchanged. No changes applied.');self.status.setTextFormat(Qt.PlainText);self.status.setWordWrap(True);layout.addWidget(self.status)
        row=QHBoxLayout();self.apply_button=QPushButton();self.apply_button.clicked.connect(self.apply);row.addWidget(self.apply_button);row.addStretch();close=QPushButton('Close');close.clicked.connect(self.reject);row.addWidget(close);layout.addLayout(row)
        self.table.itemChanged.connect(self.update_buttons);self.table.itemSelectionChanged.connect(self.describe)
        if review.proposals:self.table.selectRow(0)
        else:
            self.before.map.set_sequence(None);self.after.map.set_sequence(None);self.details.setPlainText('No verified corrections are available. Already-correct features and unsupported annotations are left unchanged. This review requires exact full-template identity and matching translation frame/genetic code; it does not infer partial features or remove review markers.')
        self.update_buttons()

    def update_buttons(self,*_):
        count=sum(self.table.item(row,0).checkState()==Qt.Checked for row in range(self.table.rowCount()));self.apply_button.setText(f'Apply Checked Corrections ({count})');self.apply_button.setEnabled(self.valid and count>0)

    def describe(self):
        row=self.table.currentRow()
        if not 0<=row<len(self.review.proposals):return
        p=self.review.proposals[row];original=self._features[p.feature_index].copy();proposed=original.copy(parts=[list(part) for part in p.after_parts])
        for preview,feature in [(self.before,original),(self.after,proposed)]:
            model=Sequence(name=self.review.source_name or 'Reviewed DNA',seq=self._dna,topology=self._topology,features=[feature]);preview.map.set_sequence(model);preview.sync_source();preview.map.select_feature(feature);preview.map.set_selection_parts(feature.parts)
        self.details.setPlainText(f'Feature: {p.name}\nExact template: {p.template_name}\nComplete coding DNA verified: {p.coding_bases:,} bases · SHA-256 {p.template_sha256}\nProtein before: {p.protein_before}\nProtein after:  {p.protein_after}\n'+('The amino-acid string is unchanged, but individual codon positions need the corrected order.\n' if p.protein_before==p.protein_after else '')+'Every proposed codon position and the computed protein were checked. This is sequence consistency, not experimental validation.')

    def apply(self):
        try:available=self.target_current()
        except (RuntimeError,ReferenceError):available=False
        if not available:self.valid=False;self.status.setText('Return to the original open document and reopen this review before applying.');self.update_buttons();return
        rows=[row for row in range(self.table.rowCount()) if self.table.item(row,0).checkState()==Qt.Checked]
        if not rows:return
        try:self.applied_count=apply_coding_orders(self.core,self.review,rows)
        except ValueError as error:self.valid=False;self.status.setText(str(error));self.update_buttons();return
        self.accept()
